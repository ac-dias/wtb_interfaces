# Recipe: FHI-aims → WanTiBEXOS (MoS₂ monolayer, PBE, no spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of FHI-aims
> will be added after the validation run.

This recipe uses **FHI-aims as distributed** (no patch). For the model **with** spin-orbit coupling, which
needs the patched FHI-aims, see [`../aims2wtb-patch`](../aims2wtb-patch/).

## Why this recipe differs from the others

Most interfaces read H(R) and S(R) that the code writes in real space. FHI-aims does not: it writes the
Hamiltonian and the overlap in **reciprocal space**, H(k) and S(k), and only at the k points you ask for. The
interface therefore works the other way around:

1. it writes a Monkhorst-Pack mesh of k points as `output band` lines for `control.in` (`--kpoints`);
2. FHI-aims writes H(k) and S(k) at each of those k points (`output hamiltonian_matrix`,
   `output overlap_matrix`);
3. the interface does the **inverse Fourier transform** on that mesh,
   H(R) = (1/N) Σ_k e^{−ik·R} H(k) (the same for S), and writes the model (`--wtb`).

The mesh sets which cells R the model contains: an N₁×N₂×N₃ mesh gives the R within that supercell, so a
denser mesh gives a longer-ranged H(R). FHI-aims does not print the spin-orbit term, so this route gives the
scalar-relativistic model (NP, or SP for a spin-polarized run).

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every
recipe).

## Contents

| file | what it is |
|------|------------|
| `aims/1_hk/` | run 1: PBE, scalar ZORA, `output hamiltonian_matrix`, `output overlap_matrix`, the 169 k points of `k-points_for_FHI.dat` |
| `aims/1_hk/k-points_for_FHI.dat` | the k points written by `aims2wtb.py --kpoints --nk 12 12 1 --shift` (a 13×13×1 mesh), already pasted into `1_hk/control.in` |
| `aims/2_bands/` | run 2: FHI-aims' own bands along Γ–M–K–Γ (no SOC), the reference |
| `aims/*/run_aims.pbs` | example PBS job scripts |
| `out-interface/` | where the converter writes its outputs |
| `wtb/input.dat`, `wtb/kpoints.dat` | WanTiBEXOS input (`fhi_tb.ham`, `DFT= S`) and k path Γ–M–K–Γ |

Both runs use the same `geometry.in` and the `light` species defaults (appended to each `control.in`).

## Requirements

FHI-aims, Python 3 with numpy for `aims2wtb.py`, WanTiBEXOS (`wtb.x`).

## Step by step

### Step 1: the list of k points (`--kpoints`)

```bash
cd aims/1_hk
python3 ../../aims2wtb.py --kpoints --nk 12 12 1 --shift
```

It writes `k-points_for_FHI.dat`: the mesh size (`Mesh_k`) and, between `Kpoint_fractional:` and
`End_Kpoint_fractional`, one `output band` line per k point (start = end, 2 points). **Copy those lines into
`control.in`**, together with

```
output hamiltonian_matrix
output overlap_matrix
```

(already done in `1_hk/control.in` for this recipe: `--nk 12 12 1` becomes a 13×13×1 mesh, 169 k points). Notes:

- even N_i are raised to N_i + 1 (the Fourier transform needs an odd mesh), and the interface prints the new
  mesh;
- `--shift` gives the points −½, −½ + 1/N, …: for N = 13, −0.5, −0.423, …, 0.423 (and −0.5 along the
  non-periodic direction, harmless for a slab); without `--shift` the mesh is centred at Γ;
- the mesh of `--wtb` (step 3) must be the same: same `--nk` and same `--shift`;
- `k_grid` (the SCF mesh) is independent of this list.

### Step 2: run FHI-aims (run 1)

```bash
qsub run_aims.pbs          # in aims/1_hk
```

Besides `aims.out`, FHI-aims writes one `KS_hamiltonian_matrix.band_<i>.kpt_1.out` and one
`KS_overlap_matrix.band_<i>.kpt_1.out` per k point (169 of each).

### Step 3: inverse Fourier transform (`--wtb`)

```bash
cd ../../out-interface
python3 ../aims2wtb.py --wtb --nk 12 12 1 --shift --directory ../aims/1_hk
```

It reads the H(k), S(k) files, checks that the number of k points matches the mesh, prints the correspondence
k ↔ R, transforms to H(R), S(R) and writes `fhi_tb.ham` (`DFT= S`, eV) and `basis_set-NP` (from `control.in`
and `geometry.in`). Options: `--polarization sp` for a spin-polarized run, `--scissor`, and the checks
`--symmetrize`, `--force-hermitian`, `--imag-threshold` (see `aims2wtb.py --help`).

### Step 4: reference bands (run 2) and WanTiBEXOS

```bash
cd aims/2_bands && qsub run_aims.pbs            # band100*.out
cp out-interface/fhi_tb.ham out-interface/basis_set-NP wtb/
cd wtb
wtb.x < input.dat
```

`wtb/kpoints.dat` is the path Γ–M–K–Γ (the file lists the segments as pairs of points: start and end); the
bands land in `wtb/out/`. The bands FHI-aims prints for a periodic system are shifted by a constant (its
potential reference): align them at one k point before comparing with `band100*.out`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).

This recipe uses `--kpoints`, `--wtb`, `--nk`, `--shift` and `--directory`; `--realspace`, `--no-soc`, `--name`, `--efermi`, `--nelec`, `--rmatrix`, `--formfactor`, `--mesh`, `--ff-ecut` and `--yes` belong to the patched route ([`../aims2wtb-patch`](../aims2wtb-patch/)).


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

The original workflow of `aims2wtb.py`, used on graphene (NP and SP).
