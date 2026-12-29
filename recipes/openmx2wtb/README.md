# Recipe: OpenMX → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

OpenMX writes its Hamiltonian and overlap in real space, atom by atom, in the binary `.scfout` file
(`HS.fileout on`), including the spin-orbit blocks of a non-collinear run. `openmx2wtb.py` reads it
directly: no Fourier transform is needed.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `openmx/mos2_soc.dat` | OpenMX input: PBE, non-collinear with SOC, PAO basis `Mo7.0-s2p1d1`, `S7.0-s2p1`, k 9×9×1, bands Γ–M–K–Γ |
| `openmx/run_openmx.pbs` | example PBS job script |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

OpenMX 3.9 or 4.0 (its `DFT_DATA19` folder: set `DATA.PATH` in the input), Python 3 with numpy (scipy for
`--formfactor`), WanTiBEXOS (`wtb.x`).

## Step by step

### Step 1: the OpenMX input

| keyword | why |
|---------|-----|
| **`HS.fileout on`** | writes H(R), S(R) (and the position-matrix integrals `OLPpo`) to `mos2_soc.scfout` |
| `scf.SpinPolarization nc` + `scf.SpinOrbit.Coupling on` | SOC; needs fully relativistic pseudopotentials (the `*_PBE19.vps` of DFT_DATA19 are, `eq.type dirac`) |
| `<Definition.of.Atomic.Species` | the PAO basis; the interface reads it from the input appended to the `.scfout` |
| `Band.dispersion on` | OpenMX's own bands (`mos2_soc.Band`), to compare with WanTiBEXOS |

### Step 2: run OpenMX

```bash
cd openmx
qsub run_openmx.pbs
```

### Step 3: convert

```bash
cd out-interface
python3 ../openmx2wtb.py ../openmx/mos2_soc.scfout --rmatrix --formfactor --mesh 12 12 1
```

It writes `openmx-SOC.dat` (H(R) − μ S(R), eV; spin up block then down; `DFT= S`), `basis_set-SOC`,
`openmx-SOC_r.dat` (position matrix, `BSE_CENTER_FILE`, from OpenMX's `OLPpo`) and `openmx-SOC_ff.bin`
(form factors, `BSE_FF_FILE`, from the radial functions of the `.pao` files). The energy zero is OpenMX's
chemical potential (`--efermi` to choose it). Drop `--rmatrix`/`--formfactor` for the bands alone.

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/openmx-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `openmx-SOC.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `scfout` (positional) | SCFOUT | the .scfout of the run (HS.fileout on) |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [openmx] |
| `--efermi` | EFERMI | energy zero in eV [the chemical potential of the run] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat, the position matrix of the basis (BSE_CENTER_FILE) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; (BSE_FF_FILE) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: real-space grid spacing, A [0.15] |
| `--pao-dir` | PAO_DIR | --formfactor: folder of the .pao files [DATA.PATH of the input + /PAO, else $OPENMX_DATA/PAO] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on MoS₂ with SOC (a = 3.19 Å): bands equal to OpenMX's `.Band` within ~1e-8 eV.
