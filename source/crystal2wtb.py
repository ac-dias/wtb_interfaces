#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
WANTIBEXOS TOOLS | MODULE: crystal2wtb
Converts CRYSTAL output files into real-space H(R) Hamiltonians
for tight-binding models in Wantibexos format.
"""

import numpy as np
import re
import sys
import os
import argparse

# Version
__version__ = "1.0.0"

# Conversion factor: 1 Hartree = 27.211386 eV
HARTREE_TO_EV = 27.211386

def print_header():
    print(fr"""
====================================================================
      WANTIBEXOS TOOLS  |  MODULE: crystal2wtb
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
# (checked on the overlap of h-BN: <s_N|p_B> and <s_N|d_B> follow the direction of the B-N bond),
# written with (l, m) in the convention of sisl/SIESTA (m = -l..l), the one of every interface.
# SP: the matrices are [[up-up, 0], [0, down-down]]: all orbitals spin up (1), then down (-1).

BOHR_TO_ANG = 0.529177210903
SHELL_LM = {"S": [(0, 0)],
            "SP": [(0, 0), (1, 1), (1, -1), (1, 0)],
            "P": [(1, 1), (1, -1), (1, 0)],
            "D": [(2, 0), (2, 1), (2, -1), (2, 2), (2, -2)],
            "F": [(3, 0), (3, 1), (3, -1), (3, 2), (3, -2), (3, 3), (3, -3)]}
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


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
    """basis_set-<NP|SP> next to the .ham; None (and why) when the table does not give the orbitals"""
    rows = parse_basis_table(filepath)
    orbs = []
    for sp, pos, first, last, kind in rows:
        lm = SHELL_LM.get(kind)
        if lm is None or len(lm) != last - first + 1 or first != len(orbs) + 1:
            return None, "shell {} {}-{} of {} not understood".format(kind, first, last, sp)
        orbs += [(sp, pos, l, m) for l, m in lm]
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
        f.write("bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for sp, pos, l, m in orbs:
                b += 1
                f.write("{}   {}   {:.10f}   {:.10f}   {:.10f}   {}   {}   {}   {}\n".format(
                    b, sp, pos[0], pos[1], pos[2], l, m, spin, ORBITAL_NAME[(l, m)]))
    return name, "{} orbitals per spin".format(len(orbs))


def write_ham_file(data, output_path, calc_type, scissor_op):
    """
    Writes the extracted data to the Wantibexos .ham format.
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
    
    parser.add_argument(
        "--output", "-o",
        default="crystal_tb.ham",
        help="Output tight-binding file; basis_set-NP/SP is written in the same folder [crystal_tb.ham]"
    )

    # Parse Arguments
    args = parser.parse_args()

    # Determine Output Filename
    if args.output != "crystal_tb.ham":
        output_file = args.output
    else:
        base_name = os.path.splitext(args.file)[0]
        output_file = f"{base_name}_tb.ham"

    # Print Header
    print_header()
    
    # Run Core Logic
    extracted_data = parse_crystal_output(args.file)
    final_dim, final_cells = write_ham_file(extracted_data, output_file, args.type, args.scissor)
    bname, why = write_basis_set(args.file, final_dim, os.path.dirname(os.path.abspath(output_file)))
    print("   [INFO] {} ({})".format("Created " + bname if bname else "basis_set not written", why))
    
    # Print Footer
    print_footer(output_file, final_dim, final_cells)
