# Recipe: Quantum ESPRESSO + PAOFLOW → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

PAOFLOW projects the Kohn-Sham states of a pw.x run onto pseudo-atomic orbitals and builds a
tight-binding Hamiltonian from the well-projected states. With a **fully relativistic** pw.x run
(`noncolin`, `lspinorb`, FR pseudopotentials) PAOFLOW works with the spinor orbitals |j, m_j⟩ and its
`j_to_lm_hamiltonian` rotates the Hamiltonian to real harmonics in spin blocks (all up, then all down), the
layout of the WanTiBEXOS SOC files. `paoflow2wtb.py` runs PAOFLOW and writes the model.

> The SOC path of `paoflow2wtb.py` (fully relativistic run → `j_to_lm_hamiltonian` → type SOC) is being
> added together with this recipe; the NP path is validated.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `qe/scf.in` | pw.x SCF: PBE, non-collinear with SOC, FR pslibrary pseudopotentials, k 12×12×1 |
| `qe/nscf.in` | pw.x non-SCF on the full 12×12×1 grid (`nosym`, `noinv`), 60 bands |
| `qe/pseudo/` | the fully relativistic pslibrary pseudopotentials (see its README) |
| `qe/run_qe_paoflow.pbs` | runs pw.x, then PAOFLOW + the converter |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

Quantum ESPRESSO, PAOFLOW 3 (with mpi4py),
the FR pseudopotentials (included in `qe/pseudo/`), WanTiBEXOS.

## Step by step

### Step 1: the pw.x inputs

| keyword | why |
|---------|-----|
| `noncolin = .true.`, `lspinorb = .true.` | spinor run with SOC; PAOFLOW detects it (`dftSO`) from the XML |
| `nosym`, `noinv` in the nscf | the full Γ-centred grid, on which H(k) is built and Fourier transformed |
| `nbnd = 60` | enough empty bands above the valence for the projectability filter |

### Step 2: run pw.x and PAOFLOW + the converter

```bash
cd qe
qsub run_qe_paoflow.pbs
```

The converter (`paoflow2wtb.py ../qe/tmp/mos2.save`) writes, in `out-interface/`, the model in both forms
WanTiBEXOS reads: `paoflow-SOC.dat` (orthogonal Löwdin basis, `DFT= W`) and `tb-SOC.dat` with
`basis_set-SOC` (`DFT= S`, S(R) = 1), plus the position matrix `paoflow_r.dat` and `paoflow-info.txt`
(projectability, checks). Options: `--configuration minimal|standard|extended` (PAOFLOW basis),
`--pthr` (projectability threshold), `--shift`.

### Step 3: bands with WanTiBEXOS

```bash
cp out-interface/tb-SOC.dat wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `tb-SOC.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).

Runs with the Python of PAOFLOW, with `mpirun` for PAOFLOW's MPI parallelism.


| option | value | what it does |
|--------|-------|--------------|
| `savedir` (positional) | SAVEDIR | the pw.x save directory (prefix.save) |
| `--configuration` | CONFIGURATION | PAOFLOW basis: minimal (the wavefunctions of the UPF files), standard or extended (the BASIS library of PAOFLOW) [minimal] |
| `--basispath` | BASISPATH | PAOFLOW's BASIS folder, for --configuration standard/extended [PAOFLOW's default] |
| `--pthr` | PTHR | projectability threshold of PAOFLOW: bands projected less than this are discarded [0.95] |
| `--shift` | SHIFT | PAOFLOW's shift eta in eV (energy above which the projected bands are filtered), or auto [auto] |
| `--shift-type` | SHIFT_TYPE | PAOFLOW's shift_type [1] |
| `--efermi` | EFERMI | Fermi level in eV written in the files [midgap on the k grid for an insulator, else 0; energies are relative to the Fermi level of the pw.x run] |
| `--seedname` | SEEDNAME | prefix of the DFT= "W" files [paoflow] |
| `--npool` | NPOOL | number of k-point pools of the PAOFLOW run (MPI parallelization over k) [1] |
| `--formfactor` | — | also write &lt;seedname&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the Loewdin orbitals (BSE_FF_FILE; needs --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: real-space grid spacing, A [the FFT grid of the pw.x cutoff] |
| `--ff-tail` | FF_TAIL | --formfactor: norm left outside the radius of each Loewdin orbital [1e-3] (the box-state bases: 1e-1 for standard, 3e-2 for extended, see README) |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | DFT= S file tb-NP: layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

The NP path is validated on Si: H(k) equal to PAOFLOW's and bands equal to pw.x's.
