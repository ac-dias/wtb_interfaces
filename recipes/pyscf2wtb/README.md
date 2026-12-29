# Recipe: PySCF (pyscf.pbc) → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

PySCF's periodic code works with Gaussian basis sets and k points; the Kohn-Sham matrix of each k point is
available from the Python API. Spin-orbit coupling enters a two-component run (`KGKS`) through the
spin-orbit part of the GTH pseudopotentials (Hartwigsen-Goedecker-Hutter, PySCF's `GTH_SOC_POTENTIALS`):
`cell.pseudo = "gth-pbe-soc"` and `mf.with_soc = True`. `pyscf2wtb.export` turns the converged run into
the WanTiBEXOS model.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `pyscf/mos2_pyscf.py` | PySCF script: DZVP-MOLOPT-SR, GTH-PBE with SOC, KGKS PBE on a 6×6×1 mesh, density fitting, export |
| `pyscf/run_pyscf.pbs` | example PBS job script (a Python with PySCF) |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

PySCF ≥ 2.6 with `GTH_SOC_POTENTIALS`, WanTiBEXOS. The two-component run is
expensive (2n × 2n complex matrices): ask for many cores and memory.

## Step by step

### Step 1: the PySCF script

| setting | why |
|---------|-----|
| `cell.pseudo = "gth-pbe-soc"` | the GTH-PBE potentials with spin-orbit coefficients (Mo q14, S q6) |
| `dft.KGKS(...)`, `mf.with_soc = True` | two-component (spinor) Kohn-Sham with the SOC of the pseudopotentials |
| `cell.make_kpts([6, 6, 1])` | a full Γ-centred mesh: the converter Fourier transforms F(k) on it |
| `pyscf2wtb.export(mf, ...)` | writes the model right after the SCF (KGKS → type SOC) |

### Step 2: run (SCF and conversion in one go)

```bash
cd pyscf
qsub run_pyscf.pbs
```

The export writes `out-interface/pyscf-SOC.dat` (`DFT= S`, eV, spin up block then down), `basis_set-SOC`
and `pyscf-SOC_r.dat` (analytic position matrix). It prints the aliasing of the k mesh (use a denser mesh if
it is large). `formfactor=(12, 12, 1)` in the export adds the form factors (analytic Fourier transform of the
Gaussian pairs).

### Step 3: bands with WanTiBEXOS

```bash
cp out-interface/pyscf-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `pyscf-SOC.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).

The command-line form reads a chkfile (`python3 pyscf2wtb.py run.chk --xc pbe ...`); this recipe calls `pyscf2wtb.export(mf, outdir, name, rmatrix, formfactor, ...)` from the script, with the same options as keyword arguments.


| option | value | what it does |
|--------|-------|--------------|
| `chkfile` (positional) | CHKFILE | the chkfile of a converged pyscf.pbc k-point SCF |
| `--xc` | XC | the functional of the run (pbe, lda, b3lyp, ...; hf for HF) |
| `--df` | gdf\|fftdf | density fitting of the run [gdf] |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [pyscf] |
| `--efermi` | EFERMI | energy zero in eV [midgap, or the highest occupied] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat (analytic) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis (BSE_FF_FILE; needs --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor --ff-method grid: grid spacing, A [0.2] |
| `--ff-method` | analytic\|grid | --formfactor: analytic Fourier transform of Gaussian pairs (exact, fast) or the real-space grid of the other interfaces [analytic] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

`pyscf2wtb.py` is validated on Si (NP), an H chain (SP) and an H chain with SOC (X2C). The GTH-SOC route
of this recipe is new: compare WanTiBEXOS' bands with `mf.mo_energy` on the mesh points.
