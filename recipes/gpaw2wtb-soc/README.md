# Recipe: GPAW (LCAO) → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. `gpaw2wtb.py --soc` itself is validated (see Reference).

GPAW adds the spin-orbit coupling after the SCF: the SOC operator lives inside the PAW sphere of each atom,
built from the radial derivative of the potential and the partial waves (`gpaw.spinorbit`), and GPAW applies
it to its Kohn-Sham states through the PAW projections. `gpaw2wtb.py --soc` applies the same operator to the
LCAO basis functions instead, through their projections P_aMi(k) = ⟨p_ai|Φ_M(k)⟩:

    H_SOC(k)[Ms, Ns'] = Σ_a P_a(k)[M]* H^a_ss' P_a(k)[N]ᵀ,   H^a = [[V_z, V_x − iV_y], [V_x + iV_y, −V_z]]

adds it to the scalar H(k) of the LCAO run and Fourier transforms both to the spinor model H(R), S(R). The
model without SOC is in [`../gpaw2wtb`](../gpaw2wtb/).

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every
recipe).

## Contents

| file | what it is |
|------|------------|
| `gpaw/mos2_gpaw.py` | GPAW script: LCAO dzp, PBE, k 9×9×1 Γ-centred, no point-group symmetry, all bands (`nbands="nao"`); then `gpaw2wtb.export(..., soc=True)` and GPAW's own SOC eigenvalues on the mesh (reference) |
| `gpaw/run_gpaw.pbs` | example PBS job script (serial, see Step 2) |
| `gpaw2wtb.py` | the converter |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input (`gpaw-SOC.dat`, `DFT= S`) and k path Γ–M–K–Γ |

## Requirements

GPAW ≥ 24 with the new calculator API (`gpaw-python`, with the PAW setups and dzp bases), WanTiBEXOS (`wtb.x`).

## Step by step

### Step 1: the GPAW script

| setting | why |
|---------|-----|
| `mode="lcao", basis="dzp"` | atomic-orbital basis: the basis of the tight-binding model |
| spin-unpolarized (default) | the SOC is added to the scalar H; the spinor file has 2 × 55 functions |
| `kpts={"size": (9, 9, 1), "gamma": True}` | Γ-centred mesh; it must cover the range of the basis (the script prints the aliasing) |
| `symmetry={"point_group": False}` | only time reversal; for the time-reversed points the converter uses P(−k) = P(k)* with the same H^a |
| `nbands="nao"` | all bands, only for the reference: GPAW's `soc_eigenstates` (second variation) then spans the whole basis, as the model does |

### Step 2: run (SCF, conversion and reference in one go)

```bash
cd gpaw
qsub run_gpaw.pbs
```

Run it **serially** (no `mpirun`): the SOC path needs the projections of every k point in one process. The
script writes:

| file | what it is |
|------|------------|
| `out-interface/gpaw-SOC.dat` | the model: H(R) − E_F S(R) and S(R), eV, spin up block then down (`DFT= S`) |
| `out-interface/basis_set-SOC` | the basis (atom, l, m, spin, orbital name) |
| `out-interface/gpaw-SOC_r.dat` | the position matrix (`BSE_CENTER_FILE`, quadrature of the pseudo basis functions, spin diagonal) |
| `gpaw/mos2.gpw` | the GPAW run |
| `gpaw/soc_eigenvalues_mesh.dat`, `gpaw/bz_kpoints.dat` | GPAW's SOC eigenvalues on the k mesh (eV), the reference |

The model is exact on the mesh points: its eigenvalues there are GPAW's `soc_eigenstates` ones.

### Step 3: bands with WanTiBEXOS

```bash
cp out-interface/gpaw-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/kpoints.dat` is the path Γ–M–K–Γ (the file lists the segments as pairs of points: start and end); the
bands land in `wtb/out/`.


## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets). Runs with `gpaw-python`; in this recipe it is called from the script as `gpaw2wtb.export(calc, outdir, name, soc=True, rmatrix=True, ...)`, with the same options as keyword arguments.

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

Validated on MoS₂ (dzp, 6×6×1): eigenvalues of the SOC model at the mesh points equal to
`gpaw.spinorbit.soc_eigenstates` within 4.2e-5 eV; spin splitting of the top valence band at K 0.150 eV.
