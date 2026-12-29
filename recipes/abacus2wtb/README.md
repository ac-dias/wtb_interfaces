# Recipe: ABACUS → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

ABACUS in LCAO mode writes H(R), S(R) and the position matrix r(R) as sparse matrices (`out_mat_hs2`,
`out_mat_r`), including the spinor case (`nspin 4`, `lspinorb 1`). `abacus2wtb.py` reads them directly.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `abacus/INPUT`, `abacus/STRU`, `abacus/KPT` | ABACUS input: LCAO, PBE, SOC, k 9×9×1, `out_mat_hs2 1 12`, `out_mat_r 1` |
| `abacus/pp_orb/` | fully relativistic PseudoDojo pseudopotentials and the DZP orbitals made for them (see its README) |
| `abacus/run_abacus.pbs` | example PBS job script |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

ABACUS 3.x; the **fully relativistic** PseudoDojo pseudopotentials and the ABACUS
orbitals generated for them are included in `abacus/pp_orb/` (see its README), Python 3 with numpy (scipy for `--formfactor`),
WanTiBEXOS.

## Step by step

### Step 1: the ABACUS input

| keyword | why |
|---------|-----|
| `basis_type lcao` | numerical atomic orbitals: the basis of the tight-binding model |
| `nspin 4`, `lspinorb 1` | non-collinear with SOC (needs the FR pseudopotentials) |
| **`out_mat_hs2 1 12`** | writes `data-HR-sparse_SPIN0.csr`, `data-SR-sparse_SPIN0.csr` (H in Ry, 12 digits) |
| **`out_mat_r 1`** | writes `data-rR-sparse.csr`, the position matrix (for `--rmatrix`) |

### Step 2: run ABACUS

```bash
cd abacus
qsub run_abacus.pbs
```

### Step 3: convert

```bash
cd out-interface
python3 ../abacus2wtb.py ../abacus --rmatrix --formfactor --mesh 12 12 1
```

It writes `abacus-SOC.dat` (`DFT= S`, eV, spin up block then down), `basis_set-SOC`, `abacus-SOC_r.dat`
and `abacus-SOC_ff.bin`. Two conventions of ABACUS are handled by the interface: its real harmonics are
(−1)^m times the usual ones (the sign of the odd-m orbitals is flipped) and, with SOC, the spin is the
innermost index (reordered into spin blocks).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/abacus-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `abacus-SOC.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `rundir` (positional) | RUNDIR | the folder of the ABACUS run (INPUT, STRU, OUT.&lt;suffix&gt;) |
| `--suffix` | SUFFIX | the suffix of INPUT [the only OUT.* folder] |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [abacus] |
| `--efermi` | EFERMI | energy zero in eV [EFERMI of the log] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat from data-rR-sparse.csr (out_mat_r 1) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; (BSE_FF_FILE) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: real-space grid spacing, A [0.15] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on GaAs with SOC: bands equal to ABACUS' `istate.info` within 8e-5 eV.
