# Recipe: CP2K → WanTiBEXOS (MoS₂ monolayer, PBE, no spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

CP2K (Quickstep, Gaussian basis) writes the Kohn-Sham and overlap matrices of every periodic image in
sparse CSR files (`KS_CSR_WRITE`/`S_CSR_WRITE` with `REAL_SPACE T`, k-point runs only). `cp2k2wtb.py`
reads them with the log of the run.

**No SOC:** CP2K has spin-orbit coupling only after the SCF (band structure, GW, TDDFPT) and writes only
the eigenvalues with SOC, never the Hamiltonian; exporting it would require modifying CP2K. This recipe is
therefore PBE without SOC (NP).

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `cp2k/mos2_np.inp` | CP2K input: PBE, DZVP-MOLOPT-SR + GTH, k 9×9×1 (full grid, no symmetry), CSR output, bands |
| `cp2k/run_cp2k.pbs` | example PBS job script |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

CP2K with k points (its data folder in `$CP2K_DATA_DIR`), Python 3 with numpy (scipy for
`--formfactor`), WanTiBEXOS.

## Step by step

### Step 1: the CP2K input

| keyword | why |
|---------|-----|
| `&KPOINTS` with `SYMMETRY F`, `FULL_GRID T` | H(R), S(R) per image exist only in k-point runs |
| **`&KS_CSR_WRITE` / `&S_CSR_WRITE` with `REAL_SPACE T`** | one CSR file per image (`mos2_np-KS_SPIN_1_R_*.csr`, `mos2_np-S_SPIN_1_R_*.csr`) |
| `&KIND ... &PRINT &KINDS BASIS_SET T` | the basis in the log (read by the interface) |
| `&BAND_STRUCTURE` | CP2K's own bands (`bands.dat`), to compare with WanTiBEXOS |

Writing the CSR files is slow when there are many images: keep the vacuum moderate.

### Step 2: run CP2K

```bash
cd cp2k
qsub run_cp2k.pbs
```

### Step 3: convert

```bash
cd out-interface
python3 ../cp2k2wtb.py ../cp2k/mos2_np.out --rmatrix --formfactor --mesh 12 12 1
```

It writes `cp2k-NP.dat` (`DFT= S`, eV), `basis_set-NP`, `cp2k-NP_r.dat` and `cp2k-NP_ff.bin` (both from
the basis file of the run; the form factors take a few minutes with the diffuse MOLOPT functions). The images of
CP2K refer to the atoms wrapped into [−½, ½) (handled by the interface).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/cp2k-NP.dat out-interface/basis_set-NP wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `cp2k-NP.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `log` (positional) | LOG | the output of the CP2K run (the .csr files next to it) |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [cp2k] |
| `--efermi` | EFERMI | energy zero in eV [the Fermi level of the log] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat, the position matrix of the basis (BSE_CENTER_FILE) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; (BSE_FF_FILE) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--ff-spacing` | FF_SPACING | --formfactor: real-space grid spacing, A [0.2: the Gaussians are smooth; F(R;0) = S to ~1e-5 for MoS2/DZVP-MOLOPT-SR] |
| `--basis-file` | FILE | --rmatrix/--formfactor: CP2K basis file(s) [BASIS_SET_FILE_NAME of the log, next to it or in $CP2K_DATA_DIR] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on MoS₂ (a = 3.19 Å): bands equal to CP2K's within 2.4e-5 eV.
