#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
WANTIBEXOS INTERFACES | INTERFACE MANAGER
An interactive wrapper to run various conversion scripts to Wantibexos format.
All target scripts are located in the 'source/' directory relative to this script.
"""

import os
import shlex
import sys

# Define color codes for a clean and beautiful interface
COLORS = {
    'header': '\033[95m',
    'blue': '\033[94m',
    'cyan': '\033[96m',
    'green': '\033[92m',
    'yellow': '\033[93m',
    'red': '\033[91m',
    'reset': '\033[0m',
    'bold': '\033[1m'
}

# Get the absolute directory where THIS script is saved (for finding the 'source' folder).
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
SOURCE_DIR = os.path.join(BASE_DIR, "source")
# The scripts run with the same Python as this menu (it must have their
# requirements: numpy, sisl, tabulate, phonopy, ... see requirements.txt).
PYTHON = shlex.quote(sys.executable or "python3")
# PySCF and GPAW may live in their own Python: set WTB_PYSCF_PYTHON / WTB_GPAW_PYTHON to it (e.g. the gpaw-python
# executable); by default the Python of this menu is used
PYSCF_PYTHON = os.environ.get("WTB_PYSCF_PYTHON", sys.executable or "python3")
GPAW_PYTHON = os.environ.get("WTB_GPAW_PYTHON", sys.executable or "python3")
q = shlex.quote

def print_banner():
    """Clears the terminal and prints the main menu banner."""
    os.system('cls' if os.name == 'nt' else 'clear')
    
    # O uso do 'fr' permite mesclar variáveis de cor com barras invertidas (\) do ASCII
    banner = fr"""{COLORS['cyan']}{COLORS['bold']}
==========================================================================
__      __   _     _  _   _____   ___   ___   ___  __  __   ___    ___ 
\ \    / /  / \   | \| | |_   _| |_ _| | _ ) | __| \ \/ /  / _ \  / __|
 \ \/\/ /  / _ \  | .` |   | |    | |  | _ \ | _|   >  <  | (_) | \__ \
  \_/\_/  /_/ \_\ |_|\_|   |_|   |___| |___/ |___| /_/\_\  \___/  |___/
                      I N T E R F A C E S
--------------------------------------------------------------------{COLORS['reset']}{COLORS['cyan']}
   ↪  The Bridge Between DFT and Tight-Binding.
   ↪  Choose your engine below to start the conversion.
      Version: 0.01
=========================================================================={COLORS['reset']}
"""
    print(banner)

def get_input(prompt, default_val):
    """
    Gets text input from the user. 
    If the user presses ENTER without typing, returns the default value.
    """
    user_in = input(f" {prompt} [{COLORS['green']}{default_val}{COLORS['reset']}]: ").strip()
    return user_in if user_in else default_val

def menu_choice(title, options, default_idx=1):
    """
    Displays a numbered sub-menu and returns the selected option's value.
    """
    print(f"\n {COLORS['cyan']}{title}:{COLORS['reset']}")
    for i, opt in enumerate(options, 1):
        print(f"   {i}. {opt[0]}")
    
    valid_choices = [str(i) for i in range(1, len(options) + 1)]
    while True:
        choice = get_input(f"Select an option [1-{len(options)}]", str(default_idx))
        if choice in valid_choices:
            return options[int(choice) - 1][1]
        print(f" {COLORS['red']}Invalid option. Please try again.{COLORS['reset']}")

def yes_no(title, default_yes=False):
    """Yes/No sub-menu; returns True for Yes."""
    opts = [("No", False), ("Yes", True)]
    return menu_choice(title, opts, 2 if default_yes else 1)

def formfactor_options(extra, orbitals=True):
    """The --formfactor (and --orbitals) options shared by siesta2wtb, wannier2wtb, paoflow2wtb, yaehmop2wtb, openmx2wtb, cp2k2wtb, abacus2wtb, pyscf2wtb, gaussian2wtb, aims2wtb, crystal2wtb, crystal2wtb-soc and turbomole2wtb.
    extra: [(prompt, flag, default)] specific to each script (blank answer = not passed)."""
    orb = lambda: (" --orbitals" if orbitals and yes_no("Also write the orbitals, to plot excitons in real space "
                                                         "(--orbitals; plot_exciton.py)?") else "")
    if not yes_no("Also write the BSE form factors (--formfactor)?"):
        return orb()
    mesh = get_input("BSE k-point mesh NGX NGY NGZ (--mesh)", "12 12 1")
    ecut = get_input("Exchange G cutoff in eV (--ff-ecut)", "100")
    opts = f" --formfactor --mesh {mesh} --ff-ecut {ecut}"
    for prompt, flag, default in extra:
        val = get_input(prompt, default)
        if val:
            opts += f" {flag} {val}"
    tol = get_input("Tolerance for equivalent q images, blank = 1e-3 (--ff-img-tol)", "")
    if tol:
        opts += f" --ff-img-tol {tol}"
    if yes_no("Write it even if larger than 1 GB, without asking (--yes)?"):
        opts += " --yes"
    if yes_no("Only the form factors, without rewriting the other files (--ff-only)?"):
        return opts + " --ff-only"
    return opts + orb()

def tb_format():
    """--format of the DFT= S converters: text (default) or the binary WTBTB001 file"""
    fmt = menu_choice("Layout of the tight-binding file (--format)",
                      [("text (default)", "text"), ("binary WTBTB001 (.bin, PARAMS_FORMAT= \"binary\")", "binary")], 1)
    return " --format binary" if fmt == "binary" else ""

def run_aims():
    """Interactive prompt to run aims2wtb.py"""
    print(f"\n{COLORS['blue']}--- FHI-aims to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "aims2wtb.py")
    
    task_options = [
        ("Generate WTB Hamiltonian (--wtb)", "--wtb"),
        ("Generate K-points (--kpoints)", "--kpoints"),
        ("Real-space H(R), S(R) and SOC of the patched FHI-aims (--realspace)", "--realspace")
    ]
    task = menu_choice("Task Selection", task_options, 1)
    
    cmd = f"{PYTHON} {script_path} {task}"
    
    # Captura a pasta atual de onde o usuário rodou o comando no terminal
    current_working_dir = os.getcwd()
    
    if task == "--realspace":
        print(" The run needs the patched FHI-aims (patches/fhi-aims) with 'output realspace_hs_soc'; for the position")
        print(" matrix and form factors also 'output basis' and 'output h_s_matrices'")
        directory = get_input("Directory path (--directory)", current_working_dir)
        fname = get_input("File written by the patched FHI-aims", "realspace-hs-soc.out")
        cmd += f" {q(fname)} --directory {q(directory)}"
        if not yes_no("Include the spin-orbit term (no: --no-soc)?", True):
            cmd += " --no-soc"
        ef = get_input("Energy zero in eV (--efermi) [blank: midgap/Fermi level of a k mesh]", "")
        if ef:
            cmd += f" --efermi {ef}"
        if yes_no("Also write the position matrix (--rmatrix)?"):
            cmd += " --rmatrix"
        cmd += formfactor_options([])
    elif task == "--wtb":
        directory = get_input("Directory path (--directory)", current_working_dir)
        nk = get_input("K-points grid (--nk)", "1 1 1")
        scissor = get_input("Scissor operator (--scissor)", "0.00000")
        
        shift_options = [
            ("No", "no"),
            ("Yes", "yes")
        ]
        shift_choice = menu_choice("Enable Shift (--shift)?", shift_options, 1)
        
        method_options = [
            ("vec (Vectorized - Fast)", "vec"),
            ("std (Standard loop)", "std")
        ]
        method = menu_choice("Evaluation Method", method_options, 1)
        
        pol_options = [
            ("Non-Polarized (np)", "np"),
            ("Spin-Polarized (sp)", "sp")
        ]
        pol = menu_choice("Polarization", pol_options, 1)
        
        cmd += f" --directory \"{directory}\" --nk {nk} --scissor {scissor} --method {method} --polarization {pol}"
        
        if shift_choice == "yes":
            cmd += " --shift"
            
    else:
        nk = get_input("K-points grid (--nk)", "1 1 1")
        
        shift_options = [
            ("No", "no"),
            ("Yes", "yes")
        ]
        shift_choice = menu_choice("Enable Shift (--shift)?", shift_options, 1)
        
        cmd += f" --nk {nk}"
        if shift_choice == "yes":
            cmd += " --shift"

    if task != "--kpoints":
        cmd += tb_format()
    execute_cmd(cmd)

def run_crystal():
    """Interactive prompt to run crystal2wtb.py"""
    print(f"\n{COLORS['blue']}--- CRYSTAL to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "crystal2wtb.py")
    
    file_path = get_input("CRYSTAL output file (--file)", "crystal.out")
    
    type_options = [
        ("AUTO (Auto-detect from output)", "AUTO"),
        ("Non-Polarized (NP)", "NP"),
        ("Spin-Polarized (SP)", "SP")
    ]
    calc_type = menu_choice("Calculation Type", type_options, 1)
    
    scissor = get_input("Scissor operator (--scissor)", "0.0")
    out_file = get_input("Output file (--output)", "crystal_tb.ham")
    
    cmd = f"{PYTHON} {script_path} --file {file_path} --type {calc_type} --scissor {scissor} --output {out_file}"
    rmatrix = yes_no("Also write the position matrix (--rmatrix; needs the .d12 and PySCF)?")
    if rmatrix:
        cmd += " --rmatrix"
    ff = formfactor_options([])
    cmd += ff
    if rmatrix or ff:
        d12 = get_input("CRYSTAL input of the run, with the basis set (--d12)", "crystal.d12")
        cmd += f" --d12 {q(d12)}"
        geo = get_input("Output of the SCF run, for the geometry with 12 digits (--geometry) [blank: the properties output]", "")
        if geo:
            cmd += f" --geometry {q(geo)}"
    cmd += tb_format()
    execute_cmd(cmd)

def run_siesta():
    """Interactive prompt to run siesta2wtb.py"""
    print(f"\n{COLORS['blue']}--- SIESTA to Wantibexos ---{COLORS['reset']}")
    route = menu_choice("Converter", [("siesta2wtb.py: through sisl (fdf; --rmatrix, --formfactor)", "sisl"),
                                      ("siesta2wtb-hsx.py: reads the HSX file directly, no sisl (SIESTA 4 and 5)", "hsx"),
                                      ("honpas2wtb-hsx.py: HONPAS runs (HSX file; Gaussian-fitted basis of nao2gto_fit.yml)",
                                       "honpas")], 1)
    if route in ("hsx", "honpas"):
        honpas = route == "honpas"
        script_path = os.path.join(SOURCE_DIR, "honpas2wtb-hsx.py" if honpas else "siesta2wtb-hsx.py")
        hsx = get_input("HSX file of the run (SaveHS true)", "RUN.HSX")
        outdir = get_input("Output folder (-o)", ".")
        name = get_input("Prefix of the TB file (--name)", "siesta")
        cmd = f"{PYTHON} {q(script_path)} {q(hsx)} -o {q(outdir)} --name {q(name)}"
        ef = get_input("Energy zero in eV (--efermi) [blank: E_F of the HSX file; SIESTA 4: of the .EIG file]", "")
        if ef:
            cmd += f" --efermi {ef}"
        if yes_no("Also write the position matrix (--rmatrix; needs "
                  f"{'nao2gto_fit.yml' if honpas else 'the *.ion.xml files'})?"):
            cmd += " --rmatrix"
        cmd += formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.15")])
        cmd += tb_format()
        execute_cmd(cmd)
        return
    script_path = os.path.join(SOURCE_DIR, "siesta2wtb.py")

    input_fdf = get_input("SIESTA input FDF file (HSX and *.ion.xml next to it)", "RUN.fdf")
    fmt_options = [
        ("binary (tb-*.bin, PARAMS_FORMAT= \"binary\")", "binary"),
        ("text (tb-*.dat, PARAMS_FORMAT= \"text\")", "text")
    ]
    fmt = menu_choice("Tight-binding file format (--format)", fmt_options, 1)

    cmd = f"{PYTHON} {script_path} {q(input_fdf)} --format {fmt}"
    if yes_no("Also write the position matrix tb-*_r.dat (--rmatrix)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.15")])

    execute_cmd(cmd)

def run_dftb():
    """Interactive prompt to run dftb2wtb.py"""
    print(f"\n{COLORS['blue']}--- DFTB+ to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "dftb2wtb.py")
    
    spin_options = [
        ("Non-Polarized (np)", "np"),
        ("Spin-Polarized (sp)", "sp")
    ]
    spin = menu_choice("Spin Type", spin_options, 1)
    
    ham_s1 = get_input("Hamiltonian spin 1 file (--ham-s1)", "hamreal1.dat")
    overlap = get_input("Overlap file (--overlap)", "overreal.dat")
    lat = get_input("Lattice file (--lat)", "lattice.dat")
    geo = get_input("Geometry .gen for basis_set (--geo) [blank: geo_end.gen or geo.gen]", "")
    
    cmd = f"{PYTHON} {script_path} --spin {spin} --ham-s1 {ham_s1} --overlap {overlap} --lat {lat}"
    if geo:
        cmd += f" --geo {q(geo)}"
    
    if spin == "sp":
        ham_s2 = get_input("Hamiltonian spin 2 file (--ham-s2)", "hamreal2.dat")
        cmd += f" --ham-s2 {ham_s2}"
    else:
        soc = get_input("Add spin-orbit coupling: dftb_in.hsd with the SpinOrbit block (--soc) [blank: no SOC]", "")
        if soc:
            cmd += f" --soc {q(soc)}"
        
    ef = get_input("Fermi energy (--ef) [leave blank if not needed]", "")
    if ef:
        cmd += f" --ef {ef}"
        
    sc = get_input("Scissor operator (--sc)", "0.0")
    if sc and sc != "0.0":
        cmd += f" --sc {sc}"

    wfc = get_input("wfc.*.hsd of the Slater-Koster set, to also write the orbitals that plot excitons in real space "
                    "(--wfc, --orbitals) [blank: no]", "")
    if wfc:
        cmd += f" --wfc {q(wfc)} --orbitals"

    cmd += tb_format()
        
    execute_cmd(cmd)

def run_paoflow():
    """Interactive prompt to run paoflow2wtb.py"""
    print(f"\n{COLORS['blue']}--- Quantum ESPRESSO (PAOFLOW) to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "paoflow2wtb.py")

    savedir = get_input("pw.x save directory (prefix.save)", "pwscf.save")
    conf_options = [
        ("minimal (the UPF wavefunctions)", "minimal"),
        ("standard", "standard"),
        ("extended", "extended")
    ]
    conf = menu_choice("PAOFLOW basis (--configuration)", conf_options, 1)
    cmd = f" {q(savedir)} --configuration {conf}"
    if conf != "minimal":
        basispath = get_input("PAOFLOW BASIS directory (--basispath) [blank: PAOFLOW's default]", "")
        if basispath:
            cmd += f" --basispath {q(basispath)}"
    pthr = get_input("Projectability threshold (--pthr)", "0.95")
    shift = get_input("Shift eta in eV, or auto (--shift)", "auto")
    seed = get_input("Seedname of the output files (--seedname)", "paoflow")
    cmd += f" --pthr {pthr} --shift {shift} --seedname {q(seed)}"
    ef = get_input("Fermi level written in the files, eV (--efermi) [blank: mid-gap or 0]", "")
    if ef:
        cmd += f" --efermi {ef}"
    # a fully relativistic pw.x run (noncolin + lspinorb) is detected by the script: SOC files
    if yes_no("DFT= S file in the non-orthogonal pseudo-atomic orbitals, with their overlap S(R) (--nonortho)?"):
        cmd += " --nonortho"
    cmd += formfactor_options([
        ("Real-space grid spacing in A (--ff-spacing) [blank: grid of the cutoff]", "--ff-spacing", ""),
        ("Norm left outside each orbital radius (--ff-tail)", "--ff-tail", "1e-3")])
    nproc = get_input("MPI processes (mpirun -np)", "1")
    if nproc not in ("", "1"):
        npool = get_input("PAOFLOW pools (--npool)", "1")
        cmd = f"mpirun -np {nproc} {PYTHON} {script_path}" + cmd + f" --npool {npool}"
    else:
        cmd = f"{PYTHON} {script_path}" + cmd

    cmd += tb_format()

    execute_cmd(cmd)

def run_wannier():
    """Interactive prompt to run wannier2wtb.py"""
    print(f"\n{COLORS['blue']}--- Wannier90 to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "wannier2wtb.py")

    sp = yes_no("Spin polarized (two Wannier90 runs, spin up and spin down)?")
    if sp:
        seed = get_input("Seedname of the spin-up run", "wannier90_up")
        down = get_input("Seedname of the spin-down run (--down)", "wannier90_dn")
    else:
        seed = get_input("Wannier90 seedname (seedname.wout, seedname_hr.dat)", "wannier90")
    ef = get_input("Fermi level written in the file, eV (--efermi)", "0.0")
    cmd = f"{PYTHON} {script_path} {q(seed)} --efermi {ef}"
    if sp:
        cmd += f" --down {q(down)}"
    elif yes_no("Layer with one k point along z: correct the z of seedname_r.dat (--rmat-2d; needs seedname.mmn, .chk)?"):
        cmd += " --rmat-2d"
    ff = formfactor_options([("Radius / sqrt(spread) of each function (--ff-radius)", "--ff-radius", "5.0")], orbitals=False)
    if ff:
        ff += menu_choice("Wannier functions from",
                          [("the plots, seedname_00001.xsf, ... (no spinors)", ""),
                           ("the UNK files and seedname.chk (--ff-unk; spinors too)", " --ff-unk"),
                           ("the same, saved to seedname_wf.bin for other meshes (--ff-save)", " --ff-unk --ff-save"),
                           ("seedname_wf.bin of an earlier run (--ff-load)", " --ff-load")], 1)
    cmd += ff

    execute_cmd(cmd)

def run_yaehmop():
    """Interactive prompt to run yaehmop2wtb.py"""
    print(f"\n{COLORS['blue']}--- YAeHMOP (extended Hueckel) to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "yaehmop2wtb.py")

    run = get_input("YAeHMOP .bind input (outputs next to it)", "RUN.bind")
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "huckel")
    cmd = f"{PYTHON} {script_path} {q(run)} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: mid-gap, or the Fermi level of the .out]", "")
    if ef:
        cmd += f" --efermi {ef}"
    rmatrix = yes_no("Also write the position matrix (--rmatrix)?")
    if rmatrix:
        cmd += " --rmatrix"
    ff = formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.1")])
    cmd += ff
    if rmatrix or ff:
        params = get_input("YAeHMOP parameter file(s) of the run (--params) [blank: exponents from the .out]", "")
        if params:
            cmd += f" --params {params}"

    cmd += tb_format()

    execute_cmd(cmd)

def run_phonopy():
    """Interactive prompt to run phonopy2wtb.py"""
    print(f"\n{COLORS['blue']}--- phonopy to Wantibexos (dynamical matrix) ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "phonopy2wtb.py")

    yaml = get_input("phonopy yaml (structure, supercell, masses)", "phonopy_disp.yaml")
    fc_options = [
        ("FORCE_CONSTANTS (--fc)", "--fc"),
        ("FORCE_SETS (--fs)", "--fs")
    ]
    fc_flag = menu_choice("Force constants source", fc_options, 1)
    fc_file = get_input("File", "FORCE_CONSTANTS" if fc_flag == "--fc" else "FORCE_SETS")
    out = get_input("Output Hamiltonian file (--output)", "tb_phonon.dat")
    unit_options = [
        ("THz^2", "thz2"),
        ("eV^2", "ev2"),
        ("meV^2", "mev2"),
        ("cm^-2", "cm2")
    ]
    units = menu_choice("Unit of omega^2 (--units)", unit_options, 1)
    cmd = f"{PYTHON} {script_path} {q(yaml)} {fc_flag} {q(fc_file)} --output {q(out)} --units {units}"
    band = get_input("q-path nodes, reduced coordinates (--band) [blank: none]", "")
    if band:
        npts = get_input("Points per segment (--band-points)", "100")
        cmd += f" --band {q(band)} --band-points {npts}"
    if yes_no("Compare omega^2 with phonopy (--check)?", True):
        cmd += " --check"

    execute_cmd(cmd)

def run_openmx():
    """Interactive prompt to run openmx2wtb.py"""
    print(f"\n{COLORS['blue']}--- OpenMX to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "openmx2wtb.py")

    scfout = get_input("OpenMX .scfout file (run with HS.fileout on)", "openmx.scfout")
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "openmx")
    cmd = f"{PYTHON} {script_path} {q(scfout)} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: the chemical potential of the run]", "")
    if ef:
        cmd += f" --efermi {ef}"
    if yes_no("Also write the position matrix (--rmatrix)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.15"),
                               ("Folder of the .pao files (--pao-dir) [blank: DATA.PATH of the input]",
                                "--pao-dir", "")])

    cmd += tb_format()

    execute_cmd(cmd)

def run_cp2k():
    """Interactive prompt to run cp2k2wtb.py"""
    print(f"\n{COLORS['blue']}--- CP2K (Gaussian basis, k-points) to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "cp2k2wtb.py")

    log = get_input("CP2K output (run with &KPOINTS and KS/S_CSR_WRITE REAL_SPACE T; .csr next to it)", "cp2k.out")
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "cp2k")
    cmd = f"{PYTHON} {script_path} {q(log)} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: the Fermi level of the log]", "")
    if ef:
        cmd += f" --efermi {ef}"
    rmatrix = yes_no("Also write the position matrix (--rmatrix)?")
    if rmatrix:
        cmd += " --rmatrix"
    ff = formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.2")])
    cmd += ff
    if rmatrix or ff:
        bf = get_input("CP2K basis file(s) (--basis-file) [blank: BASIS_SET_FILE_NAME of the log]", "")
        if bf:
            cmd += f" --basis-file {bf}"

    cmd += tb_format()

    execute_cmd(cmd)

def run_abacus():
    """Interactive prompt to run abacus2wtb.py"""
    print(f"\n{COLORS['blue']}--- ABACUS (LCAO, numerical atomic orbitals) to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "abacus2wtb.py")

    rundir = get_input("ABACUS run folder (INPUT, STRU, OUT.<suffix>; out_mat_hs2 1 12, out_mat_r 1)", ".")
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "abacus")
    cmd = f"{PYTHON} {script_path} {q(rundir)} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: EFERMI of the log]", "")
    if ef:
        cmd += f" --efermi {ef}"
    if yes_no("Also write the position matrix (--rmatrix, from out_mat_r)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.15")])

    cmd += tb_format()

    execute_cmd(cmd)

def run_pyscf():
    """Interactive prompt to run pyscf2wtb.py (with the Python of PySCF)"""
    print(f"\n{COLORS['blue']}--- PySCF (pyscf.pbc, k-points) to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "pyscf2wtb.py")
    chk = get_input("PySCF chkfile of a converged k-point SCF (full Gamma-centred mesh)", "pyscf.chk")
    xc = get_input("Functional of the run (--xc; hf for Hartree-Fock)", "pbe")
    df = menu_choice("Density fitting of the run (--df)", [("GDF (density_fit())", "gdf"), ("FFTDF (default of KRKS)", "fftdf")], 1)
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "pyscf")
    cmd = f"{PYSCF_PYTHON} {script_path} {q(chk)} --xc {q(xc)} --df {df} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: midgap or highest occupied]", "")
    if ef:
        cmd += f" --efermi {ef}"
    if yes_no("Also write the position matrix (--rmatrix, analytic)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([("Real-space grid spacing in A (--ff-spacing)", "--ff-spacing", "0.2")])
    cmd += tb_format()
    execute_cmd(cmd)

def run_gpaw():
    """Interactive prompt to run gpaw2wtb.py (with the Python of GPAW)"""
    print(f"\n{COLORS['blue']}--- GPAW (LCAO mode) to Wantibexos ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "gpaw2wtb.py")
    gpw = get_input("GPAW .gpw file (LCAO, kpts Gamma-centred, symmetry={'point_group': False})", "gpaw.gpw")
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "gpaw")
    cmd = f"{GPAW_PYTHON} {script_path} {q(gpw)} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: the Fermi level of the run]", "")
    if ef:
        cmd += f" --efermi {ef}"
    if yes_no("Also write the orbitals, to plot excitons in real space (--orbitals; plot_exciton.py)?"):
        cmd += " --orbitals"
    cmd += tb_format()
    execute_cmd(cmd)

def run_gaussian():
    """Interactive prompt to run gaussian2wtb.py"""
    print(f"\n{COLORS['blue']}--- Gaussian 16 (PBC) to Wantibexos ---{COLORS['reset']}")
    print(" The run needs iop(3/33=4) (overlap of every cell in the log), 5D 7F and formchk (see gaussian2wtb.py)")
    script_path = os.path.join(SOURCE_DIR, "gaussian2wtb.py")
    fchk = get_input("Formatted checkpoint (formchk RUN.chk RUN.fchk)", "gaussian.fchk")
    log = get_input("Gaussian log of the same run (made with iop(3/33=4))", "gaussian.log")
    outdir = get_input("Output folder (--outdir)", ".")
    name = get_input("Prefix of the TB file (--name)", "gaussian")
    cmd = f"{PYTHON} {script_path} {q(fchk)} {q(log)} --outdir {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: midgap/Fermi level of a k mesh]", "")
    if ef:
        cmd += f" --efermi {ef}"
    ov = menu_choice("Overlap S(R) (--overlap)", [("from the log (iop(3/33=4), 6 digits)", "log"),
                                                 ("quadrature of the basis of the .fchk (~1e-8, needs 5D 7F)", "quadrature")], 1)
    cmd += f" --overlap {ov}"
    if yes_no("Also write the position matrix (--rmatrix, needs 5D 7F)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([])
    cmd += tb_format()
    execute_cmd(cmd)

def run_crystal_soc():
    """Interactive prompt to run crystal2wtb-soc.py (with the Python of PySCF)"""
    print(f"\n{COLORS['blue']}--- CRYSTAL + spin-orbit of the ECPs to Wantibexos (proof of concept) ---{COLORS['reset']}")
    print(" Scalar CRYSTAL run printing FOCK/OVERLAP of the cells (PRINTOUT FGRED, OVERLAP; BASISSET) and its")
    print(" .d12 with the ECPs given by INPSOC; the SOC term is computed post-SCF with PySCF (see the script)")
    script_path = os.path.join(SOURCE_DIR, "crystal2wtb-soc.py")
    out = get_input("CRYSTAL properties output with the cell matrices", "crystal.out")
    d12 = get_input("CRYSTAL input of the run (basis set, INPSOC ECPs)", "crystal.d12")
    outdir = get_input("Output folder (-o)", ".")
    name = get_input("Prefix of the TB file (--name)", "crystal")
    cmd = f"{PYSCF_PYTHON} {q(script_path)} {q(out)} {q(d12)} -o {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: midgap/Fermi level of a k mesh]", "")
    if ef:
        cmd += f" --efermi {ef}"
    mesh = get_input("k mesh of the SOC Fourier transform (--mesh) [blank: 12 12 1 for slabs, 8 8 8 otherwise]", "")
    if mesh:
        cmd += f" --mesh {mesh}"
    geo = get_input("Output of the SCF run, for the geometry with 12 digits (--geometry) [blank: the properties output]", "")
    if geo:
        cmd += f" --geometry {q(geo)}"
    if yes_no("Also write the position matrix (--rmatrix)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([]).replace(" --mesh ", " --ff-mesh ")
    cmd += tb_format()
    execute_cmd(cmd)

def run_turbomole():
    """Interactive prompt to run turbomole2wtb.py (with the Python of PySCF: it rebuilds the overlap)"""
    print(f"\n{COLORS['blue']}--- Turbomole (riper, periodic) to Wantibexos ---{COLORS['reset']}")
    print(" Converged riper run with $kpoints nkpoints (NP, SP with $uhf, or SOC: $riper lghf on + $soghf);")
    print(" reads control, coord, (2C.)RIPER.BANDS* and riper_bands.txt; needs PySCF (see the script)")
    script_path = os.path.join(SOURCE_DIR, "turbomole2wtb.py")
    rundir = get_input("Folder of the riper run", ".")
    outdir = get_input("Output folder (-o)", ".")
    name = get_input("Prefix of the TB file (--name)", "turbomole")
    cmd = f"{PYSCF_PYTHON} {q(script_path)} {q(rundir)} -o {q(outdir)} --name {q(name)}"
    ef = get_input("Energy zero in eV (--efermi) [blank: the Fermi level of riper.out]", "")
    if ef:
        cmd += f" --efermi {ef}"
    if yes_no("Also write the position matrix (--rmatrix, analytic)?"):
        cmd += " --rmatrix"
    cmd += formfactor_options([])
    cmd += tb_format()
    execute_cmd(cmd)

def execute_cmd(cmd):
    """Executes the assembled command in the terminal."""
    print(f"\n{COLORS['yellow']}Executing: {cmd}{COLORS['reset']}\n")
    os.system(cmd)
    input(f"\n{COLORS['bold']}Press ENTER to return to the main menu...{COLORS['reset']}")

def run_lowdin():
    """Interactive prompt to run lowdin2wtb.py"""
    print(f"\n{COLORS['blue']}--- Loewdin orthogonalization (DFT= S model to DFT= W) ---{COLORS['reset']}")
    script_path = os.path.join(SOURCE_DIR, "lowdin2wtb.py")

    tb = get_input("DFT= S tight-binding file of an interface (.dat or .bin)", "tb-NP.dat")
    cmd = f"{PYTHON} {script_path} {q(tb)}"
    for prompt, flag in [("basis_set file (--basis) [blank: basis_set-<TYPE> next to the model]", "--basis"),
                         ("Position matrix *_r.dat of the basis (--rmatrix) [blank: only the centres]", "--rmatrix"),
                         ("Form factors *_ff.bin of the basis (--formfactor) [blank: none]", "--formfactor"),
                         ("Orbitals *_orb.npz of the basis, to plot excitons (--orbitals) [blank: none]", "--orbitals")]:
        val = get_input(prompt, "")
        if val:
            cmd += f" {flag} {q(val)}"
    ff = "--formfactor" in cmd
    mesh = get_input("k mesh N1 N2 N3 (--mesh)" + (" [blank: that of the form factors]" if ff else ""),
                     "" if ff else "12 12 1")
    if mesh:
        cmd += f" --mesh {mesh}"
    outdir = get_input("Output folder (--outdir)", "lowdin")
    prefix = get_input("Prefix of the output files (-o)", "lowdin")
    cmd += f" --outdir {q(outdir)} -o {q(prefix)}"
    if ff and yes_no("Only the form factors, without rewriting the other files (--ff-only)?"):
        cmd += " --ff-only"

    execute_cmd(cmd)

def main():
    """Main loop for the interactive menu."""
    while True:
        print_banner()
        print("  1. FHI-aims ")
        print("  2. CRYSTAL  ")
        print("  3. SIESTA   ")
        print("  4. DFTB+    ")
        print("  5. Quantum ESPRESSO (PAOFLOW)")
        print("  6. Wannier90")
        print("  7. YAeHMOP (extended Hueckel)")
        print("  8. phonopy (phonons)")
        print("  9. OpenMX")
        print(" 10. CP2K (Gaussian basis)")
        print(" 11. ABACUS (LCAO)")
        print(" 12. PySCF (pyscf.pbc)")
        print(" 13. GPAW (LCAO)")
        print(" 14. Gaussian 16 (PBC)")
        print(" 15. CRYSTAL + SOC of the ECPs (crystal2wtb-soc.py)")
        print(" 16. Turbomole (riper, periodic)")
        print(" 17. Loewdin orthogonalization of a DFT= S model (to DFT= W)")
        print("  0. Exit\n")
        
        choice = input(f" Select an option [0-17]: ").strip()
        
        if choice == '1':
            run_aims()
        elif choice == '2':
            run_crystal()
        elif choice == '3':
            run_siesta()
        elif choice == '4':
            run_dftb()
        elif choice == '5':
            run_paoflow()
        elif choice == '6':
            run_wannier()
        elif choice == '7':
            run_yaehmop()
        elif choice == '8':
            run_phonopy()
        elif choice == '9':
            run_openmx()
        elif choice == '10':
            run_cp2k()
        elif choice == '11':
            run_abacus()
        elif choice == '12':
            run_pyscf()
        elif choice == '13':
            run_gpaw()
        elif choice == '14':
            run_gaussian()
        elif choice == '15':
            run_crystal_soc()
        elif choice == '16':
            run_turbomole()
        elif choice == '17':
            run_lowdin()
        elif choice == '0':
            print(f"\n{COLORS['green']}Exiting... Have a great day!{COLORS['reset']}\n")
            sys.exit(0)
        else:
            print(f" {COLORS['red']}Invalid option. Please try again.{COLORS['reset']}")
            import time
            time.sleep(1)

if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print(f"\n\n{COLORS['green']}Program interrupted by user. Exiting...{COLORS['reset']}\n")
        sys.exit(0)
