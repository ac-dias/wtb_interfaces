# Recipe: Quantum ESPRESSO + Wannier90 → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

Wannier90 builds maximally localized Wannier functions from a pw.x run; with a fully relativistic run and
`spinors = true` they are spinors, and `seedname_hr.dat` is the Hamiltonian with SOC in an orthogonal basis.
`wannier2wtb.py` adds the WanTiBEXOS header (`DFT= W`) and writes the basis file; Wannier90's own
`seedname_r.dat` is the position matrix (`BSE_CENTER_FILE`).

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `qe/scf.in`, `qe/nscf.in` | pw.x: PBE with SOC (FR pslibrary); nscf on the explicit 8×8×1 list of Wannier90, `nosym` |
| `qe/mos2.win` | Wannier90: 22 spinor functions (Mo d, S p), disentanglement, `write_hr`, `write_rmn` |
| `qe/mos2.pw2wan` | pw2wannier90 input |
| `qe/pseudo/` | the fully relativistic pslibrary pseudopotentials (see its README) |
| `qe/run_qe_wannier.pbs` | pw.x scf, nscf, `wannier90.x -pp`, `pw2wannier90.x`, `wannier90.x` |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

Quantum ESPRESSO, Wannier90 3.x, the FR pseudopotentials (included in
`qe/pseudo/`), WanTiBEXOS.

## Step by step

### Step 1: the inputs

| keyword | why |
|---------|-----|
| `noncolin`, `lspinorb` (pw.x) | spinor run with SOC |
| nscf `K_POINTS crystal` list | exactly the `mp_grid`/`kpoints` of `mos2.win` (8×8×1) |
| `spinors = true`, `num_wann = 22` | Mo d (5) + 2 × S p (3), times two spin components |
| `exclude_bands = 1-12` | the semicore Mo 4s 4p and S 3s spinor bands |
| `dis_froz_max` | frozen window: set it from the band energies of `nscf.out` (a little above the CBM) |
| **`write_hr`, `write_rmn`** | `mos2_hr.dat` (the model) and `mos2_r.dat` (position matrix) |

### Step 2: run

```bash
cd qe
qsub run_qe_wannier.pbs
```

Check the spreads and the interpolated bands (`mos2_band.dat`) against pw.x before converting.

### Step 3: convert

```bash
cd out-interface
for f in mos2.win mos2.wout mos2_hr.dat mos2.nnkp mos2_r.dat; do ln -sf ../qe/$f .; done
python3 ../wannier2wtb.py mos2 --efermi <E_F of scf.out>
```

It writes `mos2-SOC.dat` (the WanTiBEXOS header with type `SOC`, read from `spinors = true` of `mos2.win` or
the `spinor_projections` of `mos2.nnkp`, then `mos2_hr.dat`; `DFT= W`) and `basis_set-SOC`, the projection of
each function. With spinors, Wannier90 alternates the spin per projection (↑, ↓ of each function), and the basis
file follows that order. `mos2_r.dat` is used as it is (`BSE_CENTER_FILE`).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/mos2-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `mos2-SOC.dat` with `DFT= W` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `seedname` | `SEEDNAME` | (positional) Wannier90 seedname: reads seedname.wout and seedname_hr.dat (and seedname_r.dat, the plotted functions for `--formfactor`) |
| `--type` | `auto|NP|SOC` | type written in the first line of the file: SOC for a spinor model (spinors = true), NP otherwise; auto reads it from seedname.nnkp (spinor_projections) or seedname.win (spinors) [auto] |
| `--down` | `SEEDNAME_DN` | spin-polarized model: the seedname of the spin-down run (seedname is then the spin-up run); writes PREFIX-SP.dat with the two hr.dat, basis_set-SP and, with both _r.dat, PREFIX-SP_r.dat |
| `-o, --output` | `PREFIX` | `--down`: prefix of the SP files [the common part of the two seednames] |
| `--efermi` | `EFERMI` | Fermi level in eV written in the header of the file [0.0] |
| `--rmat-2d` | — | layer with one k point along a3 (z): also write seedname_r2d.dat, seedname_r.dat with the z dipoles corrected (sign and centres) from seedname.mmn and seedname.chk; not with `--down` |
| `--formfactor` | — | also write seedname_ff.bin (PREFIX-SP_ff.bin with `--down`), the form factors of the Wannier functions, from their plots (seedname_00001.xsf, ...) and seedname_r.dat |
| `--mesh` | `NGX NGY NGZ` | `--formfactor`: the k-point mesh of the BSE (required) |
| `--ff-ecut` | `FF_ECUT` | `--formfactor`: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-radius` | `FF_RADIUS` | `--formfactor`: each Wannier function is cut at this many sqrt(spread) from its centre [5.0] |
| `--ff-unk` | — | `--formfactor`: build the Wannier functions from the UNK files and seedname.chk instead of the plots; needed for spinor models |
| `--ff-save` | — | `--ff-unk`: also write the functions to seedname_wf.bin, for `--ff-load` |
| `--ff-load` | — | `--formfactor`: take the functions from seedname_wf.bin instead of the UNK files (any `--mesh`, `--ff-ecut` and `--ff-radius`) |
| `--ff-nproc` | `N` | `--formfactor`: share the lattice vectors among N processes (with OMP_NUM_THREADS=1) [1] |
| `--yes` | — | `--formfactor`: write the file even when it exceeds 1 GB |
| `--ff-only` | — | write only the form factor file (implies `--formfactor`, needs `--mesh`): the other files in the output folder are not touched |
| `--ff-img-tol` | `FF_IMG_TOL` | `--formfactor`: relative tolerance on \|q\|^2 to treat periodic images of q as equivalent (they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file |

## Reference

`wannier2wtb.py` is validated on GaAs (spinless and spinor `wannier90.x -pp`).
