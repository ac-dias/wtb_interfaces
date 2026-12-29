# Recipe: GPAW (LCAO) → WanTiBEXOS (MoS₂ monolayer, PBE, no spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

In LCAO mode GPAW gives H(k) and S(k) in its atomic basis on the k mesh of the run;
`gpaw2wtb.py` Fourier transforms them to H(R), S(R).

**No SOC here:** this recipe is PBE without SOC (NP). The model with SOC, `gpaw2wtb.py --soc` (GPAW's
spin-orbit term of the PAW spheres on the LCAO basis), is in [`../gpaw2wtb-soc`](../gpaw2wtb-soc/).

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `gpaw/mos2_gpaw.py` | GPAW script: LCAO dzp, PBE, k 9×9×1 Γ-centred, no point-group symmetry, writes `mos2.gpw` |
| `gpaw/run_gpaw.pbs` | example PBS job script |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

GPAW ≥ 24 (`gpaw-python`, with the PAW setups and dzp bases), WanTiBEXOS. The
converter runs with the Python of GPAW.

## Step by step

### Step 1: the GPAW script

| setting | why |
|---------|-----|
| `mode="lcao", basis="dzp"` | atomic-orbital basis: the basis of the tight-binding model |
| `kpts={"size": (9, 9, 1), "gamma": True}` | Γ-centred mesh; it must cover the range of the basis (the script prints the aliasing) |
| `symmetry={"point_group": False}` | only time reversal: the converter completes the mesh with H(−k) = H(k)* |

### Step 2: run GPAW

```bash
cd gpaw
qsub run_gpaw.pbs
```

### Step 3: convert

```bash
cd out-interface
gpaw-python ../gpaw2wtb.py ../gpaw/mos2.gpw --rmatrix
```

It writes `gpaw-NP.dat` (`DFT= S`, eV), `basis_set-NP` and `gpaw-NP_r.dat`. GPAW's overlap includes the
PAW correction (S = S0 + P†ΔO P): the position matrix of the pseudo basis functions is checked against S0;
`--paw-correction` adds the PAW correction to it. `--formfactor --mesh 12 12 1` adds the form factors.

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/gpaw-NP.dat out-interface/basis_set-NP wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `gpaw-NP.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets). Runs with `gpaw-python`.

| option | value | what it does |
|--------|-------|--------------|
| `gpw` (positional) | GPW | the .gpw file of an LCAO run |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [gpaw] |
| `--efermi` | EFERMI | energy zero in eV [the Fermi level of the run] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat (quadrature) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis (BSE_FF_FILE, on a real-space grid; needs --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: grid spacing, A [0.15] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--paw-correction` | — | --rmatrix: add the PAW correction (atomic dipoles and dO of each projector) to the position matrix of the pseudo basis functions [off] |
| `--soc` | — | add GPAW's spin-orbit coupling (the PAW-sphere term of gpaw.spinorbit, on the LCAO basis through the projections) to the scalar H of a spin-unpolarized run and write a SOC file (2n x 2n, spin up block first) [off] |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on Si (dzp): bands equal to GPAW's off the mesh within 4e-13 eV.
