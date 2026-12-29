# Recipe: Gaussian 16 (PBC) → WanTiBEXOS (MoS₂ monolayer, PBE, no spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

Gaussian's periodic DFT keeps the Fock matrix of every cell in the checkpoint file and, with
`iop(3/33=4)`, prints the overlap of every cell in the log. `gaussian2wtb.py` reads both.

**No SOC:** Gaussian has no spin-orbit coupling in periodic DFT. This recipe is PBE without SOC (NP).

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å (Gaussian PBC: two translation vectors `Tv`, no vacuum
needed).

## Contents

| file | what it is |
|------|------------|
| `gaussian/mos2.gjf` | Gaussian input: PBE, LANL2DZ (ECP) on Mo, 6-31G(d) on S, spherical functions (`5D 7F`), `iop(3/33=4)` |
| `gaussian/run_gaussian.pbs` | runs g16 and `formchk`  |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

Gaussian 16, Python 3 with numpy (scipy for the quadratures), WanTiBEXOS.

## Step by step

### Step 1: the Gaussian input

| keyword | why |
|---------|-----|
| `Tv` lines | the periodic directions (2D) |
| **`iop(3/33=4)`** | prints `*** Overlap ***` of every cell (`PBC matrix indices` table) in the log |
| **`5D 7F`** | spherical d and f: needed for `--overlap quadrature`, `--rmatrix` and `--formfactor` |
| `GenECP` | LANL2DZ with its ECP on Mo, 6-31G(d) on S |
| `formchk` | the `.fchk` has the Fock matrix of every cell in full precision, the cell list and the basis |

The log is large (every cell's overlap). The whole k mesh is chosen by Gaussian.

### Step 2: run Gaussian

```bash
cd gaussian
qsub run_gaussian.pbs
```

### Step 3: convert

```bash
cd out-interface
python3 ../gaussian2wtb.py ../gaussian/mos2.fchk ../gaussian/mos2.log --overlap quadrature --rmatrix
```

It writes `gaussian-NP.dat` (`DFT= S`, eV), `basis_set-NP` and `gaussian-NP_r.dat`. `--overlap
quadrature` rebuilds S(R) from the basis of the `.fchk` (exact; the log has 6 digits) and checks it
against the log. `--formfactor --mesh 12 12 1` adds the form factors (bipolar quadrature).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/gaussian-NP.dat out-interface/basis_set-NP wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `gaussian-NP.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `fchk` (positional) | FCHK | the formatted checkpoint (formchk RUN.chk RUN.fchk) |
| `log` (positional) | LOG | the output of the run, made with iop(3/33=4) (overlap of every cell) |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [gaussian] |
| `--efermi` | EFERMI | energy zero in eV [from a k mesh, see above] |
| `--fermi-mesh` | FERMI_MESH | k points along each periodic direction for E_F [12] |
| `--vacuum` | VACUUM | 1D/2D: vacuum added to the atoms' extent, A [15] |
| `--overlap` | log\|quadrature | S(R) from the log (iop(3/33=4), 6 digits) or from a quadrature of the basis of the .fchk (~1e-8; checked against the log) [log] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat (quadrature of the basis) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis (BSE_FF_FILE, by bipolar quadrature; needs --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on h-BN: Γ eigenvalues equal to the orbital energies of the `.fchk`
within 1.2e-6 eV with `--overlap quadrature`.
