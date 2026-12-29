# Recipe: Turbomole (riper) → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** run and validated (see Reference).

Turbomole's periodic DFT module `riper` prints neither the Kohn-Sham nor the overlap matrix, but it keeps the
converged orbitals of **all** bands of every k point (`RIPER.BANDS`, or `2C.RIPER.BANDS` in a two-component
run). `turbomole2wtb.py` rebuilds the overlap S(k) from the basis set written in `control` (with PySCF), checks
C(k)⁺ S(k) C(k) = 1 and gets

    H(k) = S(k) C(k) ε(k) C(k)⁺ S(k)

(exact, since C is square), then H(R) by a Fourier transform over the k mesh; S(R) is computed exactly in real
space. The spin-orbit coupling comes from the self-consistent two-component run of `riper` (`$riper lghf on` +
`$soghf`) with a spin-orbit ECP on Mo.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane (the same structure in every recipe; `riper` has
true 2D periodicity, no vacuum vector).

## Contents

| file | what it is |
|------|------------|
| `turbomole/control`, `turbomole/coord` | riper input: 2D cell, k mesh 6×6, band path Γ–M–K–Γ (`kptlines`, reference bands), PBE, pob-TZVP-rev2 basis, ECP `ecp-28-dhf` on Mo (with its spin-orbit part, `lsomax`), two-component SCF |
| `turbomole/run_riper.pbs` | example PBS job script |
| `turbomole2wtb.py` | the converter |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input (`turbomole-SOC.dat`, `DFT= S`) and k path Γ–M–K–Γ |

## Requirements

Turbomole ≥ 7.8 (`riper`), Python with numpy, scipy and **PySCF** (for the overlap of the basis), WanTiBEXOS
(`wtb.x`).

## Step by step

### Step 1: the riper input

`control` is complete: the basis set, the ECP and the auxiliary basis are written in it (copied from the
Turbomole basis library), so `define` is not needed. The settings that matter for the converter:

| setting | why |
|---------|-----|
| `$periodic 2`, `$cell angs` | 2D cell; `riper` puts **a** along x and **b** in the xy plane |
| `$kpoints` / `nkpoints 6 6` | a uniform mesh (riper uses Monkhorst-Pack, shifted by half a step for even N); it must cover the range of the basis: the converter compares its eigenvalues with riper's at Γ, off the shifted mesh |
| `kptlines` | band path written by riper (`bands2c.xyz`): the reference for the WanTiBEXOS bands |
| `$riper` / `lghf on`, `$soghf` | two-component (spinor) SCF with spin-orbit coupling |
| `$uhf`, `$alpha shells`/`$beta shells` 1–23 | the two-component run starts from an unrestricted occupation (46 electrons) |
| `ecp =mo ecp-28-dhf` | Stuttgart ECP28MDF with its spin-orbit part (`lsomax= 3` in `$ecp`; Peterson et al. 2007); the pob-TZVP-rev2 basis is used with it, so the scalar model differs a little from the one with `ecp-pob-TZVP-rev2` |
| `$scfconv 8` | tight convergence: the converter uses the orbitals and energies of the last diagonalization |

For a model **without SOC**, remove `lghf on` and `$soghf` and use a closed-shell occupation (`$closed shells`
1–23), with the basis' own ECP (`ecp =mo ecp-pob-TZVP-rev2` and its `$ecp` block); for a **spin-polarized** model keep `$uhf` with the
occupations of each spin. The converter detects the type (NP, SP or SOC) from the band files.

### Step 2: run riper

```bash
cd turbomole
qsub run_riper.pbs
```

It writes `2C.RIPER.BANDS`, `2C.RIPER.BANDS.ENERGIES`, `2c_riper_bands.txt` (k points), `bands2c.xyz` and
`riper.out` (with the Fermi level, the energy zero of the model).

### Step 3: convert

```bash
python turbomole2wtb.py turbomole -o out-interface --rmatrix
```

| file | what it is |
|------|------------|
| `out-interface/turbomole-SOC.dat` | the model: H(R) − E_F S(R) and S(R), eV, 2n × 2n, spin up block then down (`DFT= S`) |
| `out-interface/basis_set-SOC` | the basis (atom, l, m, spin, orbital name) |
| `out-interface/turbomole-SOC_r.dat` | the position matrix (`BSE_CENTER_FILE`, analytic, spin diagonal) |

The converter prints max |C⁺SC − 1| (the basis of `control` reproduces riper's orbitals) and the largest
difference between the eigenvalues of the model and riper's on the mesh and at Γ (off the mesh).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/turbomole-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/kpoints.dat` is the path Γ–M–K–Γ (the file lists the segments as pairs of points: start and end); the
bands land in `wtb/out/` (`bands.dat`, energies relative to the valence band maximum).

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).

| option | value | what it does |
|--------|-------|--------------|
| `rundir` (positional) | RUNDIR | folder of the converged riper run (control, coord, RIPER.BANDS* or 2C.RIPER.BANDS*, riper_bands.txt, riper.out) |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [turbomole] |
| `--efermi` | EFERMI | energy zero in eV [the Fermi level printed in riper.out: midgap for insulators] |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |
| `--rmatrix` | — | also write &lt;name&gt;-&lt;TYPE&gt;_r.dat, &lt;m,0\|r\|n,R&gt; of the basis (analytic, PySCF) |
| `--formfactor` | — | also write &lt;name&gt;-&lt;TYPE&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis for the BSE (analytic, PySCF; needs --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV (periodic directions only) [100] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |

## Reference

Validated with this input (Turbomole 7.8.1): max |C⁺SC − 1| = 9e-7; eigenvalues of the model = riper's at Γ (off
the mesh) within 1.2e-6 eV; WanTiBEXOS bands along Γ–M–K–Γ = riper's `bands2c.xyz` within 2.9e-3 eV (mean 8e-4
eV, ±5 eV around the VBM; the residual is the Fourier interpolation of the 6×6 mesh at k points far from it);
gap 1.7677 eV (riper 1.7680), spin splitting of the top valence band at K 0.0912 eV in both (small: the
pob-TZVP-rev2 basis has no extra tight p functions for the spin-orbit term, unlike the dhf-*-2c sets). The same
check without SOC (MoS₂, h-BN), with spin polarization (ferromagnetic Li chain, 1D) and in 3D (diamond) gives
8e-5 to 2.5e-3 eV.
