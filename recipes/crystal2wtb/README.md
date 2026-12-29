# Recipe: CRYSTAL → WanTiBEXOS (MoS₂ monolayer, PBE + spin-orbit coupling)

> **Status:** inputs only, not run yet. The expected outputs and the comparison with the bands of the code itself will be added after the validation run.

CRYSTAL23 has two-component SCF with spin-orbit coupling (`TWOCOMPON`), but, as FHI-aims, it never
prints the SOC term of the Hamiltonian. This recipe takes the **scalar** Fock/KS and overlap matrices
of every cell from CRYSTAL and adds the spin-orbit part of the effective core potentials, computed by
`crystal2wtb-soc.py` with PySCF from the same ECP parameters (post-SCF, as CRYSTAL's `2NDVARIAT`). The
scalar model alone (no SOC) comes from `crystal2wtb.py`.

MoS₂ monolayer: a = 3.16 Å, S at ±1.586 Å from the Mo plane, 20 Å of vacuum (the same structure in every recipe).

## Contents

| file | what it is |
|------|------------|
| `crystal/mos2_1c.d12` | scalar run: PBE, unrestricted (`SPIN`), no symmetry (`SYMMREMO`), basis with the Mo ECP given by `INPSOC` |
| `crystal/mos2_1c.d3` | properties: prints the overlap and Fock matrices of the cells (`PRINTOUT OVERLAP, FGRED`) and the basis table |
| `crystal/mos2_2c.d12`, `mos2_2c_band.d3` | reference only: CRYSTAL's second-variational SOC (`TWOCOMPON SOC 2NDVARIAT`) and its bands |
| `crystal/run_crystal.pbs` | runs the four steps  |
| `out-interface/`, `wtb/` | converter outputs; WanTiBEXOS input and k path |

## Requirements

CRYSTAL23, a Python with PySCF for the SOC term (`crystal2wtb-soc.py`), WanTiBEXOS (`wtb.x`).

## Step by step

### Step 1: the CRYSTAL inputs

- **Basis and ECP:** Mo has cc-pVDZ-PP with the Stuttgart ECP28MDF, written in full with `INPSOC
  INTERNAL`: each ECP line has the exponent, the scalar (AREP) coefficient, the spin-orbit coefficient and
  the power. The same numbers are what PySCF uses for the SOC term, so the two codes see the same
  operator. The most diffuse functions (exponents < 0.1) were removed (CRYSTAL does not converge with them
  in a slab).
- **`SPIN` and `SYMMREMO`:** CRYSTAL's `2NDVARIAT` (the reference) needs an unrestricted reference without
  symmetry; the interface uses the same run (H_α = H_β for MoS₂).
- **Properties (`mos2_1c.d3`):** `PRINTOUT` with `OVERLAP` and `FGRED` prints S and F of each cell (lower
  triangle; the interface rebuilds the full matrices from the cells R and −R), `BASISSET` prints the basis
  table.

### Step 2: run CRYSTAL

```bash
cd crystal
qsub run_crystal.pbs
```

Use the serial `properties` (the parallel `Pproperties` interleaves the printout of the matrices), and one MPI
process per physical core for `Pcrystal`. For the 2c bands,
the band range must stay within the number of AOs (1–65) and `NEWK` must not be used.

### Step 3: convert

```bash
cd out-interface
python3 ../crystal2wtb-soc.py ../crystal/mos2_1c.prop.out ../crystal/mos2_1c.d12
```

It prints the check of the basis (overlap of PySCF's basis against CRYSTAL's S(R), ~4e-5 = the 5 digits
of CRYSTAL's printout) and writes `crystal-SOC.dat` (`DFT= S`, spin up block then down) and
`basis_set-SOC`. Without SOC: `python3 ../crystal2wtb.py -f ../crystal/mos2_1c.prop.out`.

Position matrix and form factors for the BSE (optional; analytic, with PySCF, from the basis set written in the
`.d12`; `--geometry` takes the lattice and the atoms with 12 digits from the output of the SCF run):

```bash
python3 ../crystal2wtb-soc.py ../crystal/mos2_1c.prop.out ../crystal/mos2_1c.d12 --geometry ../crystal/mos2_1c.out \
        --rmatrix --formfactor --ff-mesh 12 12 1                 # + crystal-SOC_r.dat, crystal-SOC_ff.bin
python3 ../crystal2wtb.py -f ../crystal/mos2_1c.prop.out --d12 ../crystal/mos2_1c.d12 \
        --geometry ../crystal/mos2_1c.out --rmatrix               # without SOC: <output>_r.dat
```

The check of the basis then compares the overlap of the `.d12` basis with the printed one (~1e-5, its 5
decimals). `--ff-mesh` (`--mesh` for `crystal2wtb.py`) must be the k mesh of the BSE run; for a slab only the
in-plane G vectors enter (CRYSTAL sets the vacuum direction to 500 Å).

### Step 4: bands with WanTiBEXOS

```bash
cp out-interface/crystal-SOC.dat out-interface/basis_set-SOC wtb/
cd wtb
wtb.x < input.dat
```

`wtb/input.dat` reads `crystal-SOC.dat` with `DFT= S` and `wtb/kpoints.dat` is the path Γ–M–K–Γ (the file
lists the segments as pairs of points: start and end). The bands land in `wtb/out/`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).

`crystal2wtb-soc.py` (model with SOC; runs with a Python that has PySCF):


| option | value | what it does |
|--------|-------|--------------|
| `out` (positional) | OUT | CRYSTAL properties output with FGRED and OVERLAP (scalar run) |
| `d12` (positional) | D12 | the CRYSTAL input of the run (basis set and INPSOC ECPs) |
| `-o`, `--outdir` | OUTDIR | output folder [.] |
| `--name` | NAME | prefix of the TB file [crystal] |
| `--efermi` | EFERMI | energy zero in eV [midgap of a k mesh] |
| `--mesh` | MESH MESH MESH | k mesh of the ECPso Fourier transform [12 12 1 for slabs, 8 8 8 otherwise] |
| `--geometry` | GEOMETRY | output of the SCF run, for the lattice and the atoms with 12 digits [the properties output: lattice 5 decimals, atoms 3 decimals in bohr] |
| `--rmatrix` | — | also write &lt;name&gt;-SOC_r.dat, &lt;m,0\|r\|n,R&gt; of the basis (analytic) |
| `--formfactor` | — | also write &lt;name&gt;-SOC_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis for the BSE (analytic; needs --ff-mesh) |
| `--ff-mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required; --mesh is the ECPso mesh) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV (periodic directions only) [100] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

`crystal2wtb.py` (model without SOC):


| option | value | what it does |
|--------|-------|--------------|
| `--file`, `-f` | FILE | CRYSTAL properties output with the cell matrices (input; required) |
| `--type`, `-t` | NP\|SP\|AUTO | Calculation type: NP (closed shell), SP (spin polarized: alpha and beta Fock matrices) or AUTO (detected from the output) [AUTO] |
| `--scissor`, `-s` | SCISSOR | Scissor operator in eV written in the header of the .ham file [0.0] |
| `--d12` | D12 | --rmatrix/--formfactor (required): the CRYSTAL input of the run, for the basis set in full precision (user-defined shells) |
| `--geometry` | GEOMETRY | --rmatrix/--formfactor: output of the SCF run, for the lattice and the atoms with 12 digits [the properties output: lattice 5 decimals, atoms 3 decimals in bohr] |
| `--rmatrix` | — | also write &lt;output&gt;_r.dat, &lt;m,0\|r\|n,R&gt; of the basis (analytic, PySCF; needs --d12) |
| `--formfactor` | — | also write &lt;output&gt;_ff.bin, the form factors &lt;m,0\|exp(iQ.r)\|n,R&gt; of the basis for the BSE (analytic, PySCF; needs --d12 and --mesh) |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV (periodic directions only) [100] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |
| `--output`, `-o` | OUTPUT | Output tight-binding file; basis_set-NP/SP is written in the same folder [crystal_tb.ham] |
| `--format` | text\|binary | layout of the tight-binding file: text (PARAMS_FORMAT= "text" in wtb.x) or binary WTBTB001, the same name with .bin (sparse, single precision; PARAMS_FORMAT= "binary"; the layout of siesta2wtb.py and wtb_tbfile.py) [text] |

## Reference

Validated on MoS₂ (a = 3.19 Å): SOC bands of the interface against
CRYSTAL's 2NDVARIAT within 1.8e-3 eV (5 printed digits), spin splitting at K 0.1019 vs 0.1020 eV. Basis of the
`.d12` (f shell on Mo included) against the printed overlap within 1.0e-5; ⟨i|r|i⟩ = τ_i within 5e-11 Å.
