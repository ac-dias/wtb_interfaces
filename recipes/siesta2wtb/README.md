# Recipe: SIESTA → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs updated on 2026-11-28 (structure of the other recipes, `Spin spin-orbit`, path Γ–M–K–Γ);
> to be run again for the expected outputs.

SIESTA works with numerical atomic orbitals and saves the Hamiltonian and overlap of every cell (the `.HSX`
file, `SaveHS true`), including the spin-orbit blocks. `siesta2wtb.py` reads them with **sisl** and writes the
WanTiBEXOS model: no Fourier transform is needed.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every
recipe).

## Contents

| file | what it is |
|------|------------|
| `siesta-dft/calc.fdf` | SIESTA input: PBE, DZP, `Spin spin-orbit`, k 12×12×1, `SaveHS`, bands Γ–M–K–Γ |
| `siesta-dft/struct.fdf` | the structure (included by `calc.fdf`) |
| `siesta-dft/Mo.psf`, `S.psf` | Troullier-Martins pseudopotentials, **relativistic** (`rel` in the first line: needed for SOC) |
| `siesta-dft/run_siesta.pbs` | example PBS job script |
| `siesta2wtb.py` | the converter (through sisl) |
| `siesta2wtb-hsx.py` | the converter without sisl (reads the `.HSX` file and the `*.ion.xml` files directly) |
| `out-interface/` | where the converter writes its outputs |
| `wtb/input.dat`, `wtb/kpoints.dat` | WanTiBEXOS input (`tb-soc.bin`, `DFT= S`, `PARAMS_FORMAT= "binary"`) and k path |

## Requirements

- SIESTA 4.1.
- Python 3 with **sisl** (0.14 or newer; tested with 0.14.3) and numpy.
- WanTiBEXOS (`wtb.x`).

## Step by step

### Step 1: the SIESTA input

| keyword | why |
|---------|-----|
| `Spin spin-orbit` | non-collinear with SOC (on-site SOC of the relativistic pseudopotentials) |
| **`SaveHS true`** | writes `calc.HSX`: H(R), S(R) of every cell, read by sisl |
| `CDF.Save`, `SaveRho` | NetCDF output and density (kept from the original recipe) |
| `%block BandLines` | SIESTA's own bands (`calc.bands`), the reference |

The `*.ion.xml` files SIESTA writes next to the run carry the basis (radial functions); they are needed by
`--rmatrix` and `--formfactor`.

### Step 2: run SIESTA

```bash
cd siesta-dft
qsub run_siesta.pbs
```

### Step 3: convert

`siesta2wtb.py` takes the fdf of the run and writes into the current folder, so run it in `siesta-dft/` and
move the files:

```bash
cd siesta-dft
python3 ../siesta2wtb.py calc.fdf --rmatrix
mv tb-soc* basis_set-SOC system-info-soc.txt ../out-interface/
```

It writes:

| file | what it is |
|------|------------|
| `tb-soc.bin` | the model: H(R) and S(R), eV and Å, spin up block then down (binary `WTBTB001`, read with `PARAMS_FORMAT= "binary"`; `--format text` writes `tb-soc.dat` instead) |
| `basis_set-SOC` | the basis: index, species, position, l, m, spin, orbital name |
| `system-info-soc.txt` | what sisl read (spin type, number of orbitals, Fermi level) |
| `tb-soc_r.dat` | with `--rmatrix`: the position matrix (`BSE_CENTER_FILE`), by quadrature of the orbitals of the `*.ion.xml` |
| `tb-soc_ff.bin` | with `--formfactor --mesh NGX NGY NGZ`: the form factors (`BSE_FF_FILE`) |

The type is read from the run: `NP` (no spin), `sp` (spin polarized), `nc` (non-collinear) or `soc`.

**Without sisl** (numpy, and scipy for `--rmatrix`/`--formfactor`; SIESTA 4 and 5):

```bash
cd siesta-dft
python ../siesta2wtb-hsx.py calc.HSX -o ../out-interface --rmatrix
```

writes `out-interface/siesta-SOC.dat` (text; `--format binary` for `siesta-SOC.bin`), `basis_set-SOC` and
`siesta-SOC_r.dat`: the same H(R), S(R), basis and position matrix as `siesta2wtb.py` (`--formfactor --mesh ...` for
the form factors; the basis functions come from `Mo.ion.xml` and `S.ion.xml`). With a SIESTA 4 run it also reads
`calc.XV` (cell, positions) and `calc.EIG` (Fermi level). Use `PARAMS_FILE= "siesta-SOC.dat"` in `wtb/input.dat` (and
drop `PARAMS_FORMAT`, or set it to `"text"`).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/tb-soc.bin out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/kpoints.dat` is the path Γ–M–K–Γ (the file lists the segments as pairs of points: start and end); the
bands land in `wtb/out/`. Compare with SIESTA's `calc.bands`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `fdf` (positional) | FDF | SIESTA input file (.fdf) of the converged run |
| `--format` | binary\|text | layout of the tight-binding file: binary tb-&lt;TYPE&gt;.bin (sparse, single precision; wtb.x PARAMS_FORMAT= "binary") or text tb-&lt;TYPE&gt;.dat (PARAMS_FORMAT= "text") [binary] |
| `--rmatrix` | — | also write tb-&lt;TYPE&gt;_r.dat, the position matrix &lt;i,0\|r\|j,R&gt; of the basis (BSE_CENTER_FILE), by real-space quadrature of the orbitals |
| `--formfactor` | — | also write tb-&lt;TYPE&gt;_ff.bin, the form factors &lt;i,0\|exp(iQ.r)\|j,R&gt; of the basis (BSE_FF_FILE) for the direct term of the BSE on the --mesh k mesh and the exchange term up to --ff-ecut |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required with --formfactor) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange-term G vectors up to this energy, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: real-space grid spacing, Angstrom [0.15] |
| `--yes` | — | --formfactor: do not ask before writing a form factor file larger than 1 GB |

`siesta2wtb-hsx.py`:

| option | value | what it does |
|--------|-------|--------------|
| `hsx` (positional) | HSX | the HSX file of the run (SaveHS true) |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [siesta] |
| `--efermi` | EFERMI | energy zero in eV [the Fermi level of the HSX file; SIESTA &lt;= 4.1: first line of the .EIG file] |
| `--xv` | XV | HSX files of SIESTA &lt;= 4.1 only: the .XV file of the run, for the cell and the positions [&lt;HSX name&gt;.XV] |
| `--eig` | EIG | HSX files of SIESTA &lt;= 4.1 only: the .EIG file of the run, for the Fermi level [&lt;HSX name&gt;.EIG] |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat, the position matrix &lt;i,0\|r\|j,R&gt; of the basis (BSE_CENTER_FILE), by real-space quadrature of the orbitals of the *.ion.xml files |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;i,0\|exp(iQ.r)\|j,R&gt; of the basis (BSE_FF_FILE) for the direct term of the BSE on the --mesh k mesh and the exchange term up to --ff-ecut |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange-term G vectors up to this energy, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: real-space grid spacing, Angstrom [0.15] |
| `--yes` | — | --formfactor: do not ask before writing a form factor file larger than 1 GB |
| `--ion-dir` | ION_DIR | --rmatrix/--formfactor: folder of the &lt;label&gt;.ion.xml files [the folder of the HSX file] |

## Reference

`siesta2wtb.py` is validated on Sn₃O₄: binary model, `--rmatrix` (S of the quadrature against
SIESTA's) and `--formfactor` (F(R;0) against S).
