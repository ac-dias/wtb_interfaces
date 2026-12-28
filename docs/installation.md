# Installation and usage

## Installation with `install.sh`

The recommended way is the installation script, which needs only conda (Miniforge, Miniconda or Anaconda; mamba is used if it is found):

```bash
git clone <repository> wtb_interfaces
cd wtb_interfaces
./install.sh                     # environment "wtb_interfaces" in the conda envs folder
./install.sh -p /path/to/env     # or at a given prefix
```

It

1.  creates a conda environment (conda-forge) with every dependency of the converters: numpy, scipy, sisl, tabulate, phonopy, matplotlib, PySCF and GPAW with ASE; PAOFLOW and mpi4py on request;

2.  checks that GPAW finds its PAW setups (the GPAW of conda-forge ships them, with the dzp bases);

3.  copies the converters, the menu, the patches and this manual into `<env>/share/wtb_interfaces` and writes one command per converter, named after the script without `.py` (`aims2wtb`, `crystal2wtb-soc`, `siesta2wtb`, …, `wtb_tbfile`), plus `wtb-interfaces` (the menu) and `wtb-python` (the Python of the environment). The commands call the Python of the environment by its absolute path, so they work from any folder with or without activating the environment;

4.  makes `pyscf2wtb` and `gpaw2wtb` importable in that Python (a `.pth` file), for scripts that call `pyscf2wtb.export(mf, ...)` or `gpaw2wtb.export(calc, ...)`: run them with `wtb-python`;

5.  if Environment Modules (or Lmod) is installed, writes a modulefile `wtb_interfaces` next to the other modules: in the folder of `MODULEPATH` that holds the most modulefiles (or `--module-dir`), with `sudo` if that folder is not writable (it asks for the password when needed). Without write access or sudo it goes to `<env>/share/modulefiles`, to be used with `module use`. The module puts only the commands in the `PATH` (not the Python or the MPI of the environment, so it does not conflict with other modules).

The commands are then available in any of three ways:

```bash
conda activate wtb_interfaces
module load wtb_interfaces
export PATH=<env>/share/wtb_interfaces/bin:$PATH
```

Running `install.sh` again on an existing environment only reinstalls the converters, the commands and the module (after updating the repository); `--recreate` rebuilds the environment. Options:


| option | what it does |
|:---|:---|
| `-n`, `--name NAME` | name of the environment \[`wtb_interfaces`\] |
| `-p`, `--prefix DIR` | create the environment at `DIR` instead of by name |
| `--conda CMD` | conda, mamba or micromamba executable \[mamba if found, else conda\] |
| `--python X.Y` | Python version \[3.12\] |
| `--recreate` | remove and recreate an existing environment |
| `--no-pyscf` | skip PySCF (`pyscf2wtb.py`, `turbomole2wtb.py`, `crystal2wtb-soc.py` and `crystal2wtb.py --rmatrix/--formfactor` will not work) |
| `--no-gpaw` | skip GPAW (`gpaw2wtb.py` will not work) |
| `--with-paoflow[=SRC]` | also install PAOFLOW and mpi4py (OpenMPI of conda-forge), from PyPI or from the source folder `SRC` |
| `--link-dir DIR` | also link the commands into `DIR` (e.g. `~/.local/bin`) |
| `--module-dir DIR` | folder of the modulefile \[the folder of `MODULEPATH` with the other modules; sudo if not writable\] |
| `--module-name NAME` | name of the module \[`wtb_interfaces`\] |
| `--no-module` | do not write a modulefile |
| `--dry-run` | print the commands without running them |


## Requirements (installation by hand)

Without the script, the converters need Python $\ge 3.8$ with numpy (and scipy for the quadratures and some form factors):

```bash
pip install -r requirements.txt
```

Each interface then needs the Python packages of its code:

-   `siesta2wtb.py`: **sisl** ($\ge 0.14$);

-   `honpas2wtb-hsx.py`: numpy (scipy for `--rmatrix`/`--formfactor`);

-   `phonopy2wtb.py`: **phonopy**;

-   `pyscf2wtb.py`, `turbomole2wtb.py`, `crystal2wtb-soc.py` (and `crystal2wtb.py` with `--rmatrix`/`--formfactor`): **PySCF** ($\ge 2.6$ for the GTH SOC potentials); see the table below;

-   `gpaw2wtb.py`: **GPAW** ($\ge 24$, new calculator API); it runs with GPAW’s Python (`gpaw-python`);

-   `paoflow2wtb.py`: **PAOFLOW** 3 with mpi4py; it runs in PAOFLOW’s environment;

-   the others need only numpy (and scipy).

## Which converters need PySCF { #sec-pyscf-deps }

PySCF is a dependency of these converters only; the others do not import it.

| converter | what PySCF does there | when |
|---|---|---|
| `pyscf2wtb.py` | it is the code being converted (runs inside the PySCF run, or reads its chkfile) | always |
| `turbomole2wtb.py` | overlap $S(\mathbf k)$, $S(\mathbf R)$ of the basis set (the Hamiltonian is rebuilt from it); position matrix and form factors | always |
| `crystal2wtb-soc.py` | spin–orbit integrals of the ECPs (`ECPso`); position matrix and form factors | always |
| `crystal2wtb.py` | position matrix and form factors from the basis of the `.d12` | only with `--rmatrix` / `--formfactor` |

`install.sh` installs PySCF unless `--no-pyscf` is given; in the menu, `WTB_PYSCF_PYTHON` chooses the Python that runs these converters (entries 12, 15 and 16).

## Running a converter

After `install.sh` the converters are commands (`openmx2wtb mos2.scfout ...`); from the repository they are run as `python3 source/<script>.py`. Every script prints all of its options with `--help`; they are also listed, with their defaults, at the end of each subsection of Sec. [The interfaces](interfaces/index.md#sec-interfaces). Examples:

```bash
python3 source/openmx2wtb.py mos2.scfout --rmatrix --formfactor --mesh 12 12 1
python3 source/dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat \
        --lat lattice.dat --geo geo.gen --soc dftb_in.hsd
python3 source/wannier2wtb.py mos2 --efermi -1.2
```

## The interactive menu

`wtb_interfaces.py` (“WANTIBEXOS INTERFACES $|$ INTERFACE MANAGER”) asks for the parameters of an interface, builds the command line and runs it:

```bash
python3 wtb_interfaces.py
```

It offers 17 entries: 1 FHI-aims, 2 CRYSTAL, 3 SIESTA, 4 DFTB+, 5 Quantum ESPRESSO (PAOFLOW), 6 Wannier90, 7 YAeHMOP, 8 phonopy, 9 OpenMX, 10 CP2K, 11 ABACUS, 12 PySCF, 13 GPAW, 14 Gaussian 16, 15 CRYSTAL with the SOC of the ECPs, 16 Turbomole (riper), 17 Löwdin orthogonalization of a `DFT= S` model into `DFT= W` (`lowdin2wtb.py`). The scripts run with the *same Python as the menu*, so start the menu with the Python that has the dependencies of the interface. PySCF and GPAW often live in their own Python; point the menu to them with

```bash
export WTB_PYSCF_PYTHON=/path/to/pyscf-python   # entries 12, 15 and 16
export WTB_GPAW_PYTHON=/path/to/gpaw-python     # entry 13
```
