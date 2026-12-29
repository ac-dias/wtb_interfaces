# Recipe: patched FHI-aims → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of FHI-aims
> will be added after the validation run.

FHI-aims computes the spin-orbit coupling (SOC) in real space but never writes it, and it writes the
Hamiltonian only in reciprocal space (see [`../aims2wtb`](../aims2wtb/), the recipe without the patch and
without SOC). This recipe uses the FHI-aims fork with the patch of this repository (`patches/fhi-aims`,
keyword `output realspace_hs_soc`), which writes, for every cell R, **H(R), S(R) and the three components of
the SOC operator** in one file. Since the matrices come in real space, no k mesh and no Fourier transform are
needed: `aims2wtb.py --realspace` reads the file and writes the WanTiBEXOS model with SOC.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every
recipe).

## Contents

| file | what it is |
|------|------------|
| `aims/1_realspace/` | run 1: PBE, scalar ZORA + SOC (second variation), `calculate_all_eigenstates`, `output realspace_hs_soc` (+ `output basis`, `output h_s_matrices` for the position matrix and form factors) |
| `aims/2_bands/` | run 2: FHI-aims' own bands along Γ–M–K–Γ with SOC (`band100*.out`) and without (`band100*.out.no_soc`), the reference |
| `aims/*/run_aims.pbs` | example PBS job scripts (the patched FHI-aims) |
| `out-interface/` | where the converter writes its outputs |
| `wtb/input.dat`, `wtb/kpoints.dat` | WanTiBEXOS input (`aims-SOC.dat`, `DFT= S`) and k path Γ–M–K–Γ |

Both runs use the same `geometry.in` and the `light` species defaults (appended to each `control.in`).

## Requirements

- FHI-aims **with the patch** (`patches/fhi-aims/PATCH_README.md` explains how to apply and compile it).
- Python 3 with numpy for `aims2wtb.py`; WanTiBEXOS (`wtb.x`).

## Step by step

### Step 1: the FHI-aims input (run 1)

| keyword | why |
|---------|-----|
| `relativistic atomic_zora scalar` + `include_spin_orbit non_self_consistent` | SOC is computed (second variation); the SOC matrix only exists in this mode |
| `calculate_all_eigenstates` | FHI-aims applies the SOC on all states, as the interface does (needed to compare with FHI-aims' own SOC bands) |
| **`output realspace_hs_soc`** | writes `realspace-hs-soc.out`: H(R), S(R), Π_x,y,z(R) of every cell (patch) |
| `output basis` + `output h_s_matrices` | only for `--rmatrix`/`--formfactor`: the radial functions of the basis (`<type>_<species>_<fn>_<n>_<l>.dat`, `kin_*.dat`) and `basis-indices.out` (which function each column is) |

### Step 2: run the patched FHI-aims

```bash
cd aims/1_realspace
qsub run_aims.pbs
```

Besides `aims.out`, the run writes `realspace-hs-soc.out` (Hartree, bohr; its format is in the
`PATCH_README.md`).

### Step 3: convert (`--realspace`)

```bash
cd ../../out-interface
python3 ../aims2wtb.py --realspace realspace-hs-soc.out --directory ../aims/1_realspace
```

It writes `aims-SOC.dat` (H(R) − E_F S(R) and S(R), eV, spin up block then spin down; `DFT= S`) and
`basis_set-SOC`. The energy zero is the midgap of a k mesh, from the number of electrons of `aims.out`
(`--efermi` to choose it). With `--no-soc` the same file gives the scalar-relativistic model (`aims-NP.dat`).

Position matrix and form factors for the BSE (optional):

```bash
python3 ../aims2wtb.py --realspace --directory ../aims/1_realspace --rmatrix                       # aims-SOC_r.dat
python3 ../aims2wtb.py --realspace --directory ../aims/1_realspace --formfactor --mesh 12 12 1     # aims-SOC_ff.bin
```

The interface rebuilds the orbitals from the radial functions FHI-aims writes and integrates them by bipolar
quadrature. It prints the overlap of the rebuilt orbitals against FHI-aims's S and FHI-aims's own grid error
(max |S_ii − 1|, ~1e-4 with `light` grids); the two should be about equal. `--mesh` must be the k mesh of the
BSE run.

The SOC enters as in FHI-aims (`construct_soc_hamiltonian.f90`): V_c(R) = −i Π_c(R) and
H_↑↑ = H + V_z, H_↓↓ = H − V_z, H_↑↓ = V_x − iV_y, H_↓↑ = V_x + iV_y. Two conventions of FHI-aims are handled by
the interface: the cells refer to the atoms wrapped into (−½, ½] in fractional coordinates, and the real
harmonics carry the Condon-Shortley phase (see the `PATCH_README.md`).

### Step 4: reference bands (run 2) and WanTiBEXOS

```bash
cd aims/2_bands && qsub run_aims.pbs      # band100*.out (SOC) and band100*.out.no_soc
cp out-interface/aims-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/kpoints.dat` is the path Γ–M–K–Γ (the file lists the segments as pairs of points: start and end); the
bands land in `wtb/out/`. Compare with `band100*.out`; the bands FHI-aims prints for a periodic system are
shifted by a constant (its potential reference): align them at one k point.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).

This recipe uses `--realspace`, `--directory` and, optionally, `--no-soc`, `--name`, `--efermi`, `--nelec`, `--rmatrix`, `--formfactor`, `--mesh`, `--ff-ecut`, `--yes`; `--kpoints`, `--wtb` and the options marked `--wtb` belong to the route without the patch ([`../aims2wtb`](../aims2wtb/)).


| option | value | what it does |
|--------|-------|--------------|
| `--kpoints` | — | mode: write the Monkhorst-Pack k-point list for the FHI-aims run (needs --nk) |
| `--wtb` | — | mode: Fourier transform the H(k), S(k) printed by FHI-aims to H(R), S(R) (needs --nk and --directory) |
| `--realspace` | FILE | mode: read H(R), S(R) and the spin-orbit matrix written by the patched FHI-aims (output realspace_hs_soc; patches/fhi-aims) and write &lt;name&gt;-SOC.dat (or NP/SP with --no-soc) [FILE: realspace-hs-soc.out] |
| `--nk` | N1 N2 N3 | --kpoints/--wtb (required): Monkhorst-Pack k mesh of the run, e.g. --nk 9 9 1 |
| `--no-soc` | — | --realspace: write the scalar-relativistic NP/SP file, without the spin-orbit term |
| `--name` | NAME | --realspace: prefix of the tight-binding file [aims] |
| `--efermi` | EFERMI | --realspace: energy zero in eV [midgap, or Fermi level, of a k mesh] |
| `--nelec` | NELEC | --realspace: number of electrons for the Fermi level [read from aims.out] |
| `--rmatrix` | — | --realspace: also write &lt;name&gt;-&lt;TYPE&gt;_r.dat, &lt;m,0\|r\|n,R&gt; of the basis (needs 'output basis' and 'output h_s_matrices' in the run: the radial functions and basis-indices.out) |
| `--formfactor` | — | --realspace: also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis for the BSE (same files as --rmatrix; needs --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--directory` | DIRECTORY | --wtb/--realspace: folder with the FHI-aims outputs, control.in and geometry.in [.] |
| `--shift` | — | --kpoints/--wtb: use a shifted Monkhorst-Pack mesh [not shifted, Gamma-centred] |
| `--method` | vec\|std | --wtb: Fourier transform implementation, vec (vectorized, fast) or std (plain loops; same result) [vec] |
| `--scissor` | SCISSOR | --wtb: scissor operator in eV written in the header of fhi_tb.ham [0.00] |
| `--force-hermitian` | — | --wtb: force H(R) to be Hermitian [off]. Warning: imposing this symmetry can give wrong results |
| `--imag-threshold` | IMAG_THRESHOLD | --wtb: set to zero the imaginary parts smaller than this, e.g. 1e-10 [keep all] |
| `--symmetrize` | — | --wtb: symmetrize the matrices between R and -R [off] |
| `--polarization` | np\|sp | --wtb: np (spin unpolarized) or sp (spin polarized: up and down blocks on the diagonal) [np] |
| `--format` | text\|binary | --wtb/--realspace: layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on MoS₂ (a = 3.19 Å): bands with SOC (and without, `--no-soc`) equal to
FHI-aims' within 1.3e-6 eV; with `wtb.x`, spin splitting at K 0.1460 eV (FHI-aims 0.1459 eV).
