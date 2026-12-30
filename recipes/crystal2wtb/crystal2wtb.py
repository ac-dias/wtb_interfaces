#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
WANTIBEXOS INTERFACES | MODULE: crystal2wtb
Converts CRYSTAL output files into real-space H(R) Hamiltonians
for tight-binding models in Wantibexos format.
"""

import struct
import numpy as np
import re
import sys
import os
import argparse

# Version
__version__ = "1.0.0"

# Conversion factor: 1 Hartree = 27.211386 eV
HARTREE_TO_EV = 27.211386
BOHR = 0.529177210903

def print_header():
    print(fr"""
====================================================================
      WANTIBEXOS INTERFACES  |  MODULE: crystal2wtb
--------------------------------------------------------------------
   ↪ Version     : {__version__}
   ↪ Purpose     : Convert CRYSTAL outputs into real-space H(R)
                   and prepare data for tight-binding models.
--------------------------------------------------------------------
   ->  Ready to extract your Hamiltonian matrix?
   ->  Let’s parse, discretize, and export like pros.
====================================================================
""")

def print_footer(output_file, out_dim, num_cells):
    print(fr"""
====================================================================
   ✅  crystal2wtb completed all tasks successfully
--------------------------------------------------------------------
   ->   Output file     : {output_file}
   ->   Final TB Size   : {out_dim} x {out_dim}
   ->   Lattice Vectors : {num_cells}
   ->   Use this in Wantibexos code.
--------------------------------------------------------------------
       Thanks for using Wantibexos Tools!
       Stay symmetric. Stay localized.
====================================================================
""")

def parse_crystal_output(filepath):
    """
    Reads the CRYSTAL output file and extracts parameters, 
    lattice vectors, and overlap/fock matrices.
    """
    data = {
        'fermi_energy': 0.0,
        'lattice_vectors': [],
        'orbital_count': 0,
        'overlap_cells': {},       # Key: (h, k, l), Value: matrix
        'fock_alpha_cells': {},    # Key: (h, k, l), Value: matrix (NP or SP - Spin UP)
        'fock_beta_cells': {}      # Key: (h, k, l), Value: matrix (SP - Spin DOWN)
    }
    
    # Flags and temporary storage
    lattice_found = False
    dim = 28 # Default dimension if detection fails
    
    try:
        with open(filepath, 'r') as f:
            lines = f.readlines()
    except FileNotFoundError:
        print(f"   [ERROR] File '{filepath}' not found.")
        sys.exit(1)

    print(f"   [INFO] Reading file: {filepath}...")

    # 1. Extract Global Parameters (Lattice, Fermi Energy, Dimension)
    for i, line in enumerate(lines):
        # Matrix dimension (AO)
        if "NUMBER OF AO" in line and data['orbital_count'] == 0:
            parts = line.split()
            try:
                idx = parts.index("AO")
                dim = int(parts[idx+1])
                data['orbital_count'] = dim
            except ValueError:
                pass

        # Fermi Energy
        if "FERMI ENERGY" in line:
            parts = line.split()
            try:
                idx = parts.index("ENERGY")
                data['fermi_energy'] = float(parts[idx+1])
            except ValueError:
                pass
        
        # Lattice Vectors
        if "DIRECT LATTICE VECTOR COMPONENTS" in line and not lattice_found:
            try:
                vec1 = [float(x) for x in lines[i+1].split()]
                vec2 = [float(x) for x in lines[i+2].split()]
                vec3 = [float(x) for x in lines[i+3].split()]
                data['lattice_vectors'] = [vec1, vec2, vec3]
                lattice_found = True
            except (ValueError, IndexError):
                print("   [WARNING] Error parsing lattice vectors.")
    
    if data['orbital_count'] == 0:
        data['orbital_count'] = dim
        print(f"   [WARNING] Number of orbitals not explicitly detected. Using default: {dim}")
    else:
        print(f"   [INFO] Detected Number of AOs (Orbitals): {data['orbital_count']}")
        
    print(f"   [INFO] Fermi Energy extracted: {data['fermi_energy']:.6f} Hartrees")

    # 2. Extract Matrices
    print("   [INFO] Parsing Overlap and Fock matrices...")
    current_matrix = None
    current_type = None  # 'OVERLAP', 'FOCK'
    current_hkl = None
    col_offset = 0
    dim = data['orbital_count']

    for line in lines:
        line_strip = line.strip()
        if not line_strip:
            continue

        # Detect the start of a matrix block
        if "OVERLAP MATRIX" in line or "FOCK MATRIX" in line:
            
            # Identify Matrix Type
            if "OVERLAP" in line:
                current_type = 'OVERLAP'
            else:
                current_type = 'FOCK'
            
            # Extract (h, k, l) from a string like "CELL N.   1(  0  0  0)"
            match = re.search(r'\(\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s*\)', line)
            if match:
                h, k, l = map(int, match.groups())
                current_hkl = (h, k, l)
                
                # Assign to the correct dictionary
                if current_type == 'OVERLAP':
                    target_dict = data['overlap_cells']
                else:
                    # CRYSTAL often prints FOCK (UP) and repeats the same cell for (DOWN).
                    # If (h,k,l) has not been read for FOCK yet, it goes to alpha (UP).
                    # If it already exists, it goes to beta (DOWN).
                    if current_hkl not in data['fock_alpha_cells']:
                        target_dict = data['fock_alpha_cells']
                    else:
                        target_dict = data['fock_beta_cells']
                
                # Create a new matrix filled with zeros
                current_matrix = np.zeros((dim, dim))
                target_dict[current_hkl] = current_matrix
            else:
                current_hkl = None
                current_matrix = None
            
            col_offset = 0
            continue
        
        if current_matrix is None:
            continue

        # Parsing logic for matrix columns
        is_data_line = ("." in line or "E" in line or "e" in line)
        
        if not is_data_line:
            tokens = line.split()
            # Find column offsets
            if all(t.isdigit() for t in tokens) and len(tokens) > 0:
                col_offset = int(tokens[0]) - 1
            continue
        
        # Parse data line containing matrix elements
        parts = line.split()
        try:
            row_idx = int(parts[0])
            values = [float(x) for x in parts[1:]]
            row = row_idx - 1
            
            for k, val in enumerate(values):
                col = col_offset + k
                if row < dim and col < dim:
                    # Fill symmetric/Hermitian matrix
                    current_matrix[row, col] = val
                    current_matrix[col, row] = val
        except ValueError:
            pass
            
    # CRYSTAL prints each cell as its lower triangle L(R) (the loop above mirrors it into the upper
    # one) and the cells in pairs R, -R. For a real symmetric operator X_ij(R) = X_ji(-R), so the
    # full matrix is X(R) = L(R) + L(-R)^T - diag (mirroring L(R) is right only for R = 0).
    for key in ('overlap_cells', 'fock_alpha_cells', 'fock_beta_cells'):
        data[key] = full_cells(data[key])
    print(f"   [SUCCESS] Matrices successfully extracted.")
    return data


def full_cells(cells):
    """X(R) = L(R) + L(-R)^T - diag from the lower triangles L(R) of CRYSTAL's printout"""
    out = {}
    for R, M in cells.items():
        mR = tuple(-x for x in R)
        if mR not in cells:
            # half of the cell is unknown (the printout stopped before -R): a half cell would make
            # H(k) non-Hermitian, so the cell is dropped (raise the number of printed cells in PRINTOUT)
            print(f"   [WARNING] cell {R} printed without its pair {mR}: cell dropped "
                  f"(largest element {np.abs(M).max():.1e}; print more cells to keep it)")
            continue
        L = np.tril(M)
        out[R] = L + np.tril(cells[mR]).T - np.diag(np.diag(L))
    return out

# basis_set-NP / basis_set-SP: the atomic orbitals of CRYSTAL in the order of its matrices,
#   bindex aspecie ax ay az l m spin orbital
# from the table LOCAL ATOMIC FUNCTIONS BASIS SET of the output (atom, coordinates in bohr,
# each shell with its AO numbers). Inside a shell CRYSTAL orders the components as
#   S: s   SP: s, px, py, pz   P: px, py, pz   D: dz2, dxz, dyz, dx2-y2, dxy
#   F: fz3, fxz2, fyz2, fz(x2-y2), fxyz, fx(x2-3y2), fy(3x2-y2)
#   G: m = 0, 1, -1, 2, -2, 3, -3, 4, -4 (named l4m<m>: the table of names stops at f)
# (checked on the overlap of h-BN: <s_N|p_B> and <s_N|d_B> follow the direction of the B-N bond; F and G
# against the overlap of the basis of the .d12 in PySCF, order and signs, MoS2 with f and g on Mo),
# written with (l, m) in the convention of sisl/SIESTA (m = -l..l), the one of every interface.
# SP: the matrices are [[up-up, 0], [0, down-down]]: all orbitals spin up (1), then down (-1).

BOHR_TO_ANG = 0.529177210903
SHELL_LM = {"S": [(0, 0)],
            "SP": [(0, 0), (1, 1), (1, -1), (1, 0)],
            "P": [(1, 1), (1, -1), (1, 0)],
            "D": [(2, 0), (2, 1), (2, -1), (2, 2), (2, -2)],
            "F": [(3, 0), (3, 1), (3, -1), (3, 2), (3, -2), (3, 3), (3, -3)],
            "G": [(4, 0), (4, 1), (4, -1), (4, 2), (4, -2), (4, 3), (4, -3), (4, 4), (4, -4)]}
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    """s, px, ..., the last column of basis_set-* (outside the table, e.g. g: l4m<m>)"""
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


def parse_basis_table(filepath):
    """[(species, position (A), first AO, last AO, shell type)] of the table LOCAL ATOMIC
    FUNCTIONS BASIS SET (the first one of the output)"""
    rows, atom, inside = [], None, False
    re_atom = re.compile(r"^\s+\d+\s+([A-Za-z]{1,2})\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*$")
    re_shell = re.compile(r"^\s+(\d+)(?:-\s*(\d+))?\s+(S|SP|P|D|F|G)\s*$")
    with open(filepath) as f:
        for line in f:
            if not inside:
                inside = "LOCAL ATOMIC FUNCTIONS BASIS SET" in line
                continue
            m = re_atom.match(line)
            if m:
                atom = (m.group(1).capitalize(), np.array([float(x) for x in m.group(2, 3, 4)]) * BOHR_TO_ANG)
                continue
            m = re_shell.match(line)
            if m and atom is not None:
                first = int(m.group(1))
                rows.append((atom[0], atom[1], first, int(m.group(2) or first), m.group(3)))
                continue
            if rows and line.strip() and not re.match(r"^\s+[-\d.E+]+(\s*[-\d.E+]+)*\s*$", line):
                break                                   # the end of the table
    return rows


def write_basis_set(filepath, out_dim, out_dir):
    """basis_set-<NP|SP> next to the .ham; None (and why) when the table does not give the orbitals.
    CRYSTAL lists the shells only for the first atom of each basis set: the others inherit them
    (crystal_order)"""
    try:
        crow, atoms = crystal_order(filepath)
    except SystemExit as e:
        return None, str(e)
    orbs = [(atoms[ia][0], atoms[ia][1], l, m) for ia, l, m in crow]
    if not orbs:
        return None, "no LOCAL ATOMIC FUNCTIONS BASIS SET table in the output"
    if out_dim == len(orbs):
        kind, spins = "NP", (0,)
    elif out_dim == 2 * len(orbs):
        kind, spins = "SP", (1, -1)
    else:
        return None, "{} orbitals in the table, the matrices have {}".format(len(orbs), out_dim)
    name = os.path.join(out_dir, "basis_set-" + kind)
    with open(name, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for sp, pos, l, m in orbs:
                b += 1
                f.write("{}   {}   {:.10f}   {:.10f}   {:.10f}   {}   {}   {}   {}\n".format(
                    b, sp, pos[0], pos[1], pos[2], l, m, spin, orbital_name(l, m)))
    return name, "{} orbitals per spin".format(len(orbs))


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


def write_ham_file(data, output_path, calc_type, scissor_op, fmt="text"):
    """
    Writes the extracted data to the Wantibexos .ham format (fmt text) or to the binary WTBTB001 file (fmt binary).
    """
    print(f"   [INFO] Starting conversion and writing to {output_path}...")
    
    # Auto-detect Calculation Type based on the presence of Beta (Spin Down) cells
    if calc_type == "AUTO":
        if len(data['fock_beta_cells']) > 0:
            calc_type = "SP"
            print("   [INFO] Auto-detected SP (Spin-Polarized) calculation.")
        else:
            calc_type = "NP"
            print("   [INFO] Auto-detected NP (Non-Polarized) calculation.")
    if fmt == "binary":
        vecs = np.array(data['lattice_vectors'], float)
        dim = data['orbital_count']
        z = np.zeros((dim, dim))
        images = []
        for R in sorted(data['overlap_cells'].keys()):
            S = data['overlap_cells'][R]
            Hu = data['fock_alpha_cells'].get(R, z) * HARTREE_TO_EV
            if calc_type == "SP":
                Hd = data['fock_beta_cells'].get(R, z) * HARTREE_TO_EV
                H, S = np.block([[Hu, z], [z, Hd]]), np.block([[S, z], [z, S]])
            else:
                H = Hu
            images.append((np.array(R) @ vecs, H, S))
        how = write_tb_binary(output_path, calc_type, vecs, images, scissor=scissor_op,
                              fermi=data['fermi_energy'] * HARTREE_TO_EV)
        print(f"   [INFO] {output_path} written ({how})")
        return images[0][1].shape[0], len(images)

    with open(output_path, 'w') as f:
        # Line 1: Calculation Type (NP or SP)
        f.write(f"{calc_type}\n")
        
        # Line 2: Scissor Operator
        f.write(f"{scissor_op}\n")
        
        # Line 3: Fermi Energy (CONVERTED TO EV)
        fermi_ev = data['fermi_energy'] * HARTREE_TO_EV
        f.write(f"{fermi_ev:.6f}\n")
        
        # Lines 4-6: Lattice Parameters (Vectors a1, a2, a3)
        vecs = data['lattice_vectors']
        if not vecs:
            print("   [WARNING] No lattice vectors found. Using generic 1.0 diagonal matrix.")
            vecs = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            
        for v in vecs:
            f.write(f"{v[0]:12.8f} {v[1]:12.8f} {v[2]:12.8f}\n")
            
        # Line 7: Matrix Size (Number of total orbitals considering spin)
        dim = data['orbital_count']
        
        if calc_type == "SP":
            out_dim = dim * 2  # Block diagonal structure doubles the output size
        else:
            out_dim = dim
            
        f.write(f"{out_dim}\n")
        
        # Line 8: Number of lattice positions
        sorted_keys = sorted(data['overlap_cells'].keys())
        num_cells = len(sorted_keys)
        f.write(f"{num_cells}\n")
        
        # Line 9: Header (Informational)
        f.write("#rcell x      rcell y      rcell z      i   j        Re[H]        Im[H]          Overlap\n")
        
        # Line 10+: Matrix Data Loop
        count = 0
        for (h, k, l) in sorted_keys:
            # Calculate R vectors based on direct lattice vectors
            Rx = h * vecs[0][0] + k * vecs[1][0] + l * vecs[2][0]
            Ry = h * vecs[0][1] + k * vecs[1][1] + l * vecs[2][1]
            Rz = h * vecs[0][2] + k * vecs[1][2] + l * vecs[2][2]
            
            mat_overlap = data['overlap_cells'].get((h,k,l), np.zeros((dim, dim)))
            
            if calc_type == "SP":
                mat_fock_up = data['fock_alpha_cells'].get((h,k,l), np.zeros((dim, dim)))
                mat_fock_dw = data['fock_beta_cells'].get((h,k,l), np.zeros((dim, dim)))
                
                # Loop over the expanded 2N x 2N matrix (row index i fastest: wtb.x reads in this
                # order and ignores the i j columns)
                for j in range(out_dim):
                    for i in range(out_dim):
                        
                        # Top-Left Quadrant: Up-Up block
                        if i < dim and j < dim:
                            H_val = mat_fock_up[i, j] * HARTREE_TO_EV
                            S_val = mat_overlap[i, j]
                            
                        # Bottom-Right Quadrant: Down-Down block
                        elif i >= dim and j >= dim:
                            H_val = mat_fock_dw[i - dim, j - dim] * HARTREE_TO_EV
                            S_val = mat_overlap[i - dim, j - dim]
                            
                        # Off-diagonal Quadrants: Up-Down / Down-Up blocks (Zero coupling)
                        else:
                            H_val = 0.0
                            S_val = 0.0
                        
                        # Write the real space matrix element (index from 1 to 2N)
                        f.write(f"{Rx:12.8f} {Ry:12.8f} {Rz:12.8f} {i+1:3d} {j+1:3d} {H_val:15.8f} {0.0:12.8f} {S_val:15.8f}\n")
                        count += 1
            else:
                # Non-Polarized case
                mat_fock = data['fock_alpha_cells'].get((h,k,l), np.zeros((dim, dim)))
                for j in range(dim):                 # row index i fastest (wtb.x order)
                    for i in range(dim):
                        S_val = mat_overlap[i, j]
                        H_real = mat_fock[i, j] * HARTREE_TO_EV
                        f.write(f"{Rx:12.8f} {Ry:12.8f} {Rz:12.8f} {i+1:3d} {j+1:3d} {H_real:15.8f} {0.0:12.8f} {S_val:15.8f}\n")
                        count += 1
                        
    print(f"   [INFO] Fermi energy and Fock matrix converted to eV (Factor: {HARTREE_TO_EV}).")
    print(f"   [INFO] Overlap matrix kept raw (dimensionless).")
    return out_dim, num_cells

# ------------------------------------------------------------------ basis functions (--rmatrix, --formfactor)
# The position matrix and the form factors need the basis functions. The table of the output prints the
# exponents and coefficients with 4 digits only, so the basis is read from the CRYSTAL input (.d12, full
# precision; user-defined shells, ITYB = 0, as crystal2wtb-soc.py reads it), built as a PySCF basis and
# matched to CRYSTAL's AOs: the order inside each shell is SHELL_LM, the normalization and the sign of each
# AO come from the overlap of the output (scale from the diagonal of S(0), signs from the off-diagonal
# elements), and S of every cell is checked. The integrals are analytic (PySCF/libcint): X(R) = <i,0|r|j,R>
# with int1e_r, F(R;Q) = <m,0|exp(iQ.r)|n,R> with ft_aopair (copied from pyscf2wtb.py). PySCF is imported
# only for these options. Geometry: the properties output prints the lattice with 5 decimals (A) and the
# atoms with 3 (bohr); --geometry takes them, with 12 digits, from the output of the SCF run.
SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se "
           "Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho "
           "Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()
LAT_L = {0: [0], 1: [0, 1], 2: [1], 3: [2], 4: [3], 5: [4]}       # CRYSTAL shell type -> l of its parts (SP: s, p)
ECP_KEYS = ("HAYWLC", "HAYWSC", "BARTHE", "DURAND", "COLUSC", "COLULC", "STUTSC", "STUTLC", "COLUSH", "STUTSH")


def read_d12_shells(path):
    """{conventional atomic number (Z or 200+Z): [(lat, exponents (bohr^-2), s coefficients, p coefficients
    or None)]} of the basis-set block of a CRYSTAL input (user-defined shells, ITYB = 0); the ECPs (INPUT,
    INPSOC or a library keyword) are skipped: they do not change the basis functions"""
    lines = [l.split("!")[0].strip() for l in open(path).read().splitlines()]
    i = 0
    while lines[i].upper() != "END":                  # the geometry block ends at the first END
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
        up = lines[i].upper()
        if up.startswith(("INPUT", "INPSOC")):
            soc = up.startswith("INPSOC")
            i += 2 if soc else 1
            counts = [int(x) for x in lines[i].split()[1:]]
            i += 1 + sum(counts)
        elif up[:6] in ECP_KEYS:
            i += 1
        shells = []
        for _ in range(nsh):
            w = lines[i].split()
            ityb, lat, ng, scal = int(w[0]), int(w[1]), int(w[2]), float(w[4])
            if ityb != 0:
                raise SystemExit(f"{path}: only user-defined shells (ITYB = 0) are supported by --rmatrix/--formfactor "
                                 "(write the basis explicitly in the .d12)")
            prims = [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(ng)]
            e = np.array([q[0] for q in prims]) * scal ** 2
            cs = np.array([q[1] for q in prims])
            cp = np.array([q[2] for q in prims]) if lat == 1 else None
            shells.append((lat, e, cs, cp))
            i += 1 + ng
        out[z] = shells
    if not out:
        raise SystemExit(f"{path}: no basis set block after the geometry")
    return out


def pyscf_basis(shells):
    """the shells as a PySCF basis (SP: an s and a p shell)"""
    bas = []
    for lat, e, cs, cp in shells:
        if lat == 1:
            bas.append([0] + [[a, c] for a, c in zip(e, cs)])
            bas.append([1] + [[a, c] for a, c in zip(e, cp)])
        else:
            bas.append([LAT_L[lat][0]] + [[a, c] for a, c in zip(e, cs)])
    return bas


def crystal_order(path):
    """[(atom index, l, m)] of CRYSTAL's AOs and [(species, position A)] from the table LOCAL ATOMIC FUNCTIONS
    BASIS SET (an atom printed without shells has those of the previous atom of its species)"""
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
                atoms.append((m.group(1).capitalize(), np.array([float(x) for x in m.group(2, 3, 4)]) * BOHR_TO_ANG))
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
        for kind in shells[ia] or first[sp]:
            if kind not in SHELL_LM:
                raise SystemExit(f"{kind} shells are not supported")
            out += [(ia, l, m) for l, m in SHELL_LM[kind]]
    return out, atoms


def read_scf_geometry(path):
    """lattice (3, 3) and Cartesian positions (A) with 12 digits from the output of the SCF run
    (DIRECT LATTICE VECTORS CARTESIAN COMPONENTS, CARTESIAN COORDINATES - PRIMITIVE CELL; the last ones)"""
    lines = open(path, errors="replace").read().splitlines()
    lat, pos = None, None
    for i, l in enumerate(lines):
        if "DIRECT LATTICE VECTORS CARTESIAN COMPONENTS (ANGSTROM)" in l:
            lat = np.array([[float(x) for x in lines[i + 2 + k].split()] for k in range(3)])
        if "CARTESIAN COORDINATES - PRIMITIVE CELL" in l:
            pos, k = [], i + 4
            while k < len(lines) and len(lines[k].split()) == 6 and lines[k].split()[0].isdigit():
                pos.append([float(x) for x in lines[k].split()[3:6]])
                k += 1
            pos = np.array(pos)
    if lat is None or pos is None:
        raise SystemExit(f"{path}: no 'DIRECT LATTICE VECTORS CARTESIAN COMPONENTS' / 'CARTESIAN COORDINATES - "
                         "PRIMITIVE CELL' (give the output of the SCF run)")
    return lat, pos


def build_basis_cell(atoms, lat, shells_by_z):
    """a PySCF Cell with the atoms (A) and the basis of the .d12 (no ECP: only the basis functions matter)"""
    from pyscf.pbc import gto
    basis, ne = {}, 0
    for z, sh in shells_by_z.items():
        basis.setdefault(SYMBOLS[z % 200], pyscf_basis(sh))
    missing = sorted({sp for sp, _ in atoms if sp not in basis})
    if missing:
        raise SystemExit(f"no basis for {', '.join(missing)} in the .d12")
    cell = gto.Cell()
    cell.atom = [(sp, p) for sp, p in atoms]
    cell.a = lat
    cell.unit = "Angstrom"
    cell.basis = basis
    cell.spin = sum(SYMBOLS.index(sp) for sp, _ in atoms) % 2
    cell.dimension = 3
    cell.verbose = 0
    cell.precision = 1e-10
    cell.build()
    return cell


def pyscf_order(cell):
    """[(atom, shell index, l, m)] of PySCF's AOs (spherical: p x y z, l >= 2 m = -l..l)"""
    out = []
    for ib in range(cell.nbas):
        a, l = cell.bas_atom(ib), cell.bas_angular(ib)
        for _ in range(cell.bas_nctr(ib)):
            ms = (1, -1, 0) if l == 1 else tuple(range(-l, l + 1))
            out += [(a, ib, l, m) for m in ms]
    return out


def shifted(cell, R):
    """the cell's atoms translated by the lattice vector R (integers), as a molecule-like copy"""
    c = cell.copy()
    A = cell.lattice_vectors()
    c.atom = [(cell.atom_symbol(i), cell.atom_coord(i) + np.asarray(R) @ A) for i in range(cell.natm)]
    c.unit = "Bohr"
    c.build(False, False)
    return c


def match_basis(cell, crow, S_cr):
    """perm (PySCF AO of each CRYSTAL AO) and d (factor of each CRYSTAL AO: scale and sign) with
    phi_CRYSTAL = d phi_PySCF[perm]; the largest |d S_PySCF d - S_CRYSTAL| over the elements CRYSTAL printed
    non-zero, and the largest |S_PySCF| where it printed 0 (pairs CRYSTAL neglects by its integral tolerances,
    TOLINTEG: e.g. the overlap of two diffuse g shells of neighbouring atoms, 3e-4 in the test, is 0 there)"""
    from pyscf import gto as mgto
    occ, seen, pkeys = {}, {}, []
    for a, ib, l, m in pyscf_order(cell):
        if (a, ib) not in seen:
            occ[(a, l)] = occ.get((a, l), -1) + 1
            seen[(a, ib)] = occ[(a, l)]
        pkeys.append((a, l, seen[(a, ib)], m))
    firsts = {l: SHELL_LM[k][0][1] for l, k in ((0, "S"), (1, "P"), (2, "D"), (3, "F"), (4, "G"))}
    occ, ck = {}, []
    for a, l, m in crow:
        if m == firsts[l]:
            occ[(a, l)] = occ.get((a, l), -1) + 1
        ck.append((a, l, occ[(a, l)], m))
    index = {k: i for i, k in enumerate(pkeys)}
    perm = np.array([index[k] for k in ck])
    Sp = {R: mgto.intor_cross("int1e_ovlp", cell, shifted(cell, R))[np.ix_(perm, perm)] for R in S_cr}
    scale = np.sqrt(np.abs(np.diag(S_cr[(0, 0, 0)]) / np.diag(Sp[(0, 0, 0)])))
    # signs: s_i s_j = sign(S_CRYSTAL_ij S_PySCF_ij) on the large elements; the signs of the leading
    # eigenvector of sum_R sign-weighted products (exact when every AO overlaps another AO noticeably)
    M = sum(S_cr[R] * Sp[R] for R in S_cr)
    M = M - np.diag(np.diag(M))
    w, v = np.linalg.eigh(M + M.T)
    sign = np.where(v[:, -1] >= 0, 1.0, -1.0)
    d = scale * sign
    dS = dz = 0.0
    for R in S_cr:
        E = np.abs(Sp[R] * np.outer(d, d) - S_cr[R])
        zero = S_cr[R] == 0.0
        dS = max(dS, float(E[~zero].max(initial=0.0)))
        dz = max(dz, float(E[zero].max(initial=0.0)))
    return perm, d, dS, dz


def position_matrix(cell, Rs, perm, d):
    """{R: X (n, n, 3)} in A on CRYSTAL's AOs, X_ij(R) = <i,0| r |j,R>, r from the origin (int1e_r), and
    the analytic overlap {R: S} of the same functions"""
    from pyscf import gto as mgto
    out, Sa = {}, {}
    dd = np.outer(d, d)
    with cell.with_common_orig((0.0, 0.0, 0.0)):
        for R in Rs:
            c2 = shifted(cell, R)
            X = np.moveaxis(mgto.intor_cross("int1e_r", cell, c2), 0, -1)
            out[R] = X[np.ix_(perm, perm)] * dd[:, :, None] * BOHR_TO_ANG
            Sa[R] = mgto.intor_cross("int1e_ovlp", cell, c2)[np.ix_(perm, perm)] * dd
    return out, Sa


def r_checks(X, Sa, tau, lat):
    """max |<i|r|i> - tau_i| and max |X_ij(R) - X_ji(-R) - R S_ij(R)| (analytic S): A"""
    dd = np.abs(np.einsum("iic->ic", X[(0, 0, 0)]) - tau).max()
    dt = max(np.abs(X[R] - np.transpose(X[tuple(-x for x in R)], (1, 0, 2))
                    - Sa[R][:, :, None] * (np.array(R) @ lat)).max() for R in X if tuple(-x for x in R) in X)
    return dd, dt


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"crystal2wtb.py: <m,0|r|n,R> (Angstrom) of the CRYSTAL basis of {source}\n")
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
# The Q sets, lattice vectors and the file writer are copied verbatim from wtb_formfactor.py (via
# pyscf2wtb.py; if they change there, change them here too). F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>, r from
# the origin of the lattice; Q: the vectors of the BSE mesh (shortest images, as bse_q_images of
# WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= ff_ecut, computed analytically (ft_aopair). For SLAB
# and POLYMER runs CRYSTAL sets the non-periodic lattice parameters formally to 500 A: only the periodic
# directions are kept (G and R). File <name>-<TYPE>_ff.bin: 'WTBFF001'; norb, nR, nQ, ndir, nexc,
# mesh(3); ecut; lat(3,3); tau(3,norb); R(3,nR); Qc(3,nQ); complex(4) F(norb,norb,nR,nQ).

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


def atom_radius(cell, a, precision=1e-8):
    """the largest cutoff radius (A) of the shells of atom a (pyscf.pbc.gto.cell.bas_rcut)"""
    from pyscf.pbc.gto.cell import bas_rcut
    return max(bas_rcut(cell, ib, precision) for ib in range(cell.nbas) if cell.bas_atom(ib) == a) * BOHR


def atom_functions(cell, atom_of, idx, factor):
    """[(centre, rc, values, number of orbitals)] for write_orbitals; orbital i = factor[i] * PySCF function idx[i], on
    the atom atom_of[i]"""
    from pyscf.gto.eval_gto import eval_gto
    out = []
    for a, xyz in enumerate(cell.atom_coords()):
        sh0, sh1, p0, _ = cell.aoslice_by_atom()[a]
        own = np.nonzero(np.asarray(atom_of) == a)[0]

        def values(v, xyz=xyz, sh=(sh0, sh1), col=np.asarray(idx)[own] - p0, fac=np.asarray(factor)[own]):
            ao = eval_gto(cell, "GTOval_sph", np.asarray(v) / BOHR + xyz, shls_slice=sh)
            return (np.asarray(ao)[:, col] * fac).T * BOHR ** -1.5

        out.append((xyz * BOHR, atom_radius(cell, a), values, len(own)))
    return out


def formfactor_file_crystal(path, cell, perm, d, S_cr, kind, mesh, ecut, yes, periodic, tol=1e-8):
    """<name>-<TYPE>_ff.bin on CRYSTAL's AOs by PySCF's analytic Fourier transform of Gaussian pairs
    (pyscf.gto.ft_ao.ft_aopair, as pyscf2wtb.py): F_mn(R; Q) exactly, for a molecule made of the cell and the
    cell shifted by R, G = -Q; the same F on both spin blocks for SP. Returns the largest |F(R; 0) - S(R)|
    against the printed overlap."""
    from pyscf import gto as mgto
    from pyscf.gto.ft_ao import ft_aopair
    nspin = 1 if kind == "NP" else 2
    lat = cell.lattice_vectors() * BOHR
    xyz = cell.atom_coords() * BOHR
    no = cell.nao_nr()
    atom_p = np.array([x[0] for x in pyscf_order(cell)])
    atom_c = atom_p[perm]
    rads = [atom_radius(cell, a, tol) for a in range(cell.natm)]
    tau = xyz[atom_c]
    R = lattice_vectors(lat, tau, np.array(rads)[atom_c], periodic=periodic)
    Qd, Qe = direct_q(lat, mesh), exchange_g(lat, ecut)
    Qe = Qe[np.all((Qe == 0) | np.array(periodic)[None, :], axis=1)]
    Qc = np.vstack([Qd, Qe])
    confirm_size(path, nspin * no, len(R), len(Qc), yes, len(Qd), len(Qe))
    Gv = -(Qc @ recip(lat)) * BOHR                           # 1/bohr, G = -Q
    writer = FFWriter(path, lat, np.vstack([tau] * nspin), R, Qc, len(Qd), mesh, ecut)

    def as_mol(c):
        m = mgto.Mole()
        m.atom = [(c.atom_symbol(i), c.atom_coord(i)) for i in range(c.natm)]
        m.basis, m.unit, m.cart, m.verbose = c._basis, "Bohr", c.cart, 0
        m.spin = int(sum(mgto.charge(c.atom_symbol(i)) for i in range(c.natm))) % 2
        return m.build(False, False)

    m0 = as_mol(cell)
    nb0 = m0.nbas
    dd = np.outer(d, d)
    for iR, Rv in enumerate(R):
        mm = mgto.conc_mol(m0, as_mol(shifted(cell, Rv)))
        F = np.asarray(ft_aopair(mm, Gv, shls_slice=(0, nb0, nb0, 2 * nb0)))      # (nQ, n(cell 0), n(cell R))
        F = (F[:, perm][:, :, perm] * dd[None]).transpose(0, 2, 1).astype(np.complex64)   # (nQ, n, m)
        for s_ in range(nspin):
            writer.F[:, iR, s_ * no:(s_ + 1) * no, s_ * no:(s_ + 1) * no] = F
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        S = S_cr.get(tuple(int(x) for x in Rv))
        if S is not None:                           # over the elements CRYSTAL printed non-zero (match_basis)
            E = np.abs(np.asarray(ff["F"][iq0, iR]).T[:no, :no] - S)
            dS = max(dS, float(E[S != 0.0].max(initial=0.0)))
    return dS, len(Qd), len(Qe)


def basis_integrals(args, data, out_dim, output_file):
    """--rmatrix / --formfactor: the basis of the .d12 matched to CRYSTAL's AOs on the printed overlap"""
    crow, atoms = crystal_order(args.file)
    n = len(crow)
    S_cr = data["overlap_cells"]
    kind = "NP" if out_dim == n else "SP"
    if args.geometry:
        lat, pos = read_scf_geometry(args.geometry)
        if len(pos) != len(atoms) or np.abs(pos - np.array([p for _, p in atoms])).max() > 2e-3:
            raise SystemExit(f"{args.geometry}: the atoms differ from the ones of {args.file} (same run?)")
        atoms = [(sp, p) for (sp, _), p in zip(atoms, pos)]
        src = "geometry of " + os.path.basename(args.geometry)
    else:
        lat = np.array(data["lattice_vectors"])
        src = "geometry of the properties output (lattice 5 decimals, atoms 3 decimals in bohr; --geometry for 12 digits)"
    periodic = [bool(np.linalg.norm(v) < 499.0) for v in lat]       # CRYSTAL: 500 A for non-periodic directions
    cell = build_basis_cell(atoms, lat, read_d12_shells(args.d12))
    if cell.nao_nr() != n:
        raise SystemExit(f"the .d12 gives {cell.nao_nr()} AOs, the output {n}")
    perm, d, dS, dz = match_basis(cell, crow, S_cr)
    print(f"   [INFO] basis of {os.path.basename(args.d12)} ({src}): max |S_PySCF(R) - S_CRYSTAL(R)| = {dS:.1e} "
          f"(the printed S has 5 decimals); max |S_PySCF| where CRYSTAL has 0 (neglected by TOLINTEG) = {dz:.1e}")
    if dS > 1e-4:
        print("   [WARNING] the basis of the .d12 does not reproduce the overlap of the output", file=sys.stderr)
    base = os.path.splitext(output_file)[0]
    if args.orbitals:
        write_orbitals(base + "_orb.npz", lat, kind, os.path.join(os.path.dirname(output_file), "basis_set-" + kind),
                       atom_functions(cell, [a for a, _, _ in crow], perm, d))
    if args.rmatrix:
        Rs = sorted(S_cr)
        X, Sa = position_matrix(cell, Rs, perm, d)
        dd, dt = r_checks(X, Sa, np.array([atoms[a][1] for a, _, _ in crow]), lat)
        print(f"   [INFO] r checks: max |<i|r|i> - tau_i| = {dd:.1e} A; max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {dt:.1e} A")
        rfile = base + "_r.dat"
        write_rmatrix(rfile, X, 1 if kind == "NP" else 2, os.path.basename(args.d12))
        print(f"   [INFO] Created {rfile} (BSE_CENTER_FILE)")
    if args.formfactor:
        ffile = base + "_ff.bin"
        dF, nd, ne = formfactor_file_crystal(ffile, cell, perm, d, S_cr, kind, tuple(args.mesh), args.ff_ecut,
                                             args.yes, periodic)
        print(f"   [INFO] Created {ffile} (BSE_FF_FILE; analytic); max |F(R;0) - S(R)| = {dF:.1e} (printed S)")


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


# ================= MAIN EXECUTION =================

if __name__ == "__main__":
    
    # Initialize Argument Parser
    parser = argparse.ArgumentParser(
        description="CRYSTAL -> WanTiBEXOS tight-binding input (DFT= \"S\"): reads the Fock/Kohn-Sham and overlap "
                    "matrices of every cell printed by the CRYSTAL properties program (PRINTOUT with FGRED and "
                    "OVERLAP, plus BASISSET for the basis table) and writes the .ham file (H(R) in eV, S(R)) and "
                    "basis_set-NP/SP next to it. Spin-orbit coupling: see crystal2wtb-soc.py.",
        epilog="Example: python crystal2wtb.py -f mos2_prop.out -t AUTO -o mos2.ham"
    )
    
    # Define Arguments
    parser.add_argument(
        "--file", "-f", 
        required=True, 
        help="CRYSTAL properties output with the cell matrices (input; required)"
    )
    
    parser.add_argument(
        "--type", "-t", 
        choices=["NP", "SP", "AUTO"], 
        default="AUTO", 
        help="Calculation type: NP (closed shell), SP (spin polarized: alpha and beta Fock matrices) or "
             "AUTO (detected from the output) [AUTO]"
    )
    
    parser.add_argument(
        "--scissor", "-s", 
        type=float, 
        default=0.0, 
        help="Scissor operator in eV written in the header of the .ham file [0.0]"
    )
    
    parser.add_argument("--d12", default=None,
                        help="--rmatrix/--formfactor (required): the CRYSTAL input of the run, for the basis set in full "
                             "precision (user-defined shells)")
    parser.add_argument("--geometry", default=None,
                        help="--rmatrix/--formfactor: output of the SCF run, for the lattice and the atoms with 12 digits "
                             "[the properties output: lattice 5 decimals, atoms 3 decimals in bohr]")
    parser.add_argument("--rmatrix", action="store_true",
                        help="also write <output>_r.dat, <m,0|r|n,R> of the basis (analytic, PySCF; needs --d12)")
    parser.add_argument("--formfactor", action="store_true",
                        help="also write <output>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis for the BSE "
                             "(analytic, PySCF; needs --d12 and --mesh)")
    parser.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                        help="--formfactor: the k-point mesh of the BSE (required)")
    parser.add_argument("--ff-ecut", type=float, default=100.0,
                        help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV (periodic directions only) [100]")
    parser.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")

    parser.add_argument(
        "--output", "-o",
        default="crystal_tb.ham",
        help="Output tight-binding file; basis_set-NP/SP is written in the same folder [crystal_tb.ham]"
    )

    # Parse Arguments
    parser.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    parser.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    parser.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    parser.add_argument("--orbitals", action="store_true", help=ORB_HELP)
    parser.add_argument("--orbitals-only", action="store_true", help=ORB_ONLY_HELP)
    args = parser.parse_args()
    if not args.ff_img_tol >= 0.0:
        parser.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = args.ff_img_tol
    if args.orbitals_only:
        if args.ff_only:
            parser.error("choose --ff-only or --orbitals-only")
        args.orbitals, args.formfactor, args.rmatrix, args.format = True, False, False, "binary"
    if args.ff_only:
        args.formfactor, args.rmatrix, args.format = True, False, "binary"
    if (args.rmatrix or args.formfactor or args.orbitals) and not args.d12:
        parser.error("--rmatrix, --formfactor and --orbitals need --d12 (the CRYSTAL input with the basis set)")
    if args.formfactor and args.mesh is None:
        parser.error("--formfactor needs --mesh NGX NGY NGZ")

    # Determine Output Filename
    if args.output != "crystal_tb.ham":
        output_file = args.output
    else:
        base_name = os.path.splitext(args.file)[0]
        output_file = f"{base_name}_tb.ham"
    if args.ff_only or args.orbitals_only:
        output_file = os.path.join(ff_only_dir(os.path.dirname(os.path.abspath(output_file))),
                                   os.path.basename(output_file))

    # Print Header
    print_header()
    
    # Run Core Logic
    extracted_data = parse_crystal_output(args.file)
    final_dim, final_cells = write_ham_file(extracted_data, tb_name(output_file, args.format), args.type, args.scissor,
                                            args.format)
    output_file_tb = tb_name(output_file, args.format)
    bname, why = write_basis_set(args.file, final_dim, os.path.dirname(os.path.abspath(output_file)))
    print("   [INFO] {} ({})".format("Created " + bname if bname else "basis_set not written", why))
    if args.rmatrix or args.formfactor or args.orbitals:
        basis_integrals(args, extracted_data, final_dim, output_file)
    
    # Print Footer
    print_footer(output_file_tb, final_dim, final_cells)
    ff_only_finish()
