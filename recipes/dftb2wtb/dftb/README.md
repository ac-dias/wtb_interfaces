# DFTB+ → WanTiBEXOS with spin-orbit coupling: MoS₂ monolayer

DFTB+ cannot write the real-space Hamiltonian of a spin-orbit run (`WriteRealHS` stops for any
two-component Hamiltonian). Its spin-orbit term, however, is an **on-site** term, ξ_l **L·S** on each
shell of each atom, built from the constants of the `SpinOrbit` block. `dftb2wtb.py --soc` therefore
takes the scalar H(R), S(R) written by DFTB+ and adds that term itself, reading the same `SpinOrbit`
block, exactly as DFTB+ does (`addOnsiteSpinOrbitHam` for `Dual = No`; for `Dual = Yes`, the default,
the dual-population form H(R) += ½ (V S(R) + S(R) V)).

## Files

| File | What it is |
|---|---|
| `Mo-Mo.skf`, `Mo-S.skf`, `S-Mo.skf`, `S-S.skf` | Slater-Koster parameters (s, p, d on Mo and S) |
| `dftb_in_spin_blocks.hsd` | the `SpinOrbit` block: ξ of the s, p, d shells (Hartree) |
| `geo.gen`, `lattice.dat` | MoS₂ monolayer (a = 3.16 Å, S at ±1.586 Å, 25 Å vacuum); lattice vectors for `--lat` |
| `dftb_in_1_scf.hsd` | 1. scalar SCC run (12×12 k mesh): converged charges |
| `dftb_in_2_realhs.hsd` | 2. reads the charges and writes `hamreal1.dat`, `overreal.dat` (`WriteRealHS`) |
| `dftb_in_3_soc_scf.hsd` | 3. (reference only) self-consistent SOC run of DFTB+ |
| `dftb_in_4_soc_bands.hsd` | 4. (reference only) SOC bands of DFTB+ along Γ–M–K–Γ |

## How to run

Each input is the `dftb_in.hsd` of one step; run each in this folder (or copy the files):

```bash
# with DFTB+ (dftb+) in the PATH
cp dftb_in_1_scf.hsd dftb_in.hsd && dftb+ > scf.out          # charges.bin
cp dftb_in_2_realhs.hsd dftb_in.hsd && dftb+ > realhs.out    # hamreal1.dat, overreal.dat (stops after writing)

python ../dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat --lat lattice.dat \
       --geo geo.gen --soc dftb_in_spin_blocks.hsd
# -> dftb.ham (type SOC, 2n x 2n, spin up block first, eV) and basis_set-SOC
```

`--soc` accepts the `dftb_in.hsd` of a SOC run or any file containing its `SpinOrbit` block. The
constants are in Hartree unless a unit is given (`Mo [eV] = { ... }`); `Dual = No` inside the block
selects the plain on-site form.

## Position matrix and form factors

`--rmatrix` writes `dftb_r.dat` (`BSE_CENTER_FILE`) and `--formfactor` writes `dftb_ff.bin` (`BSE_FF_FILE`).
The `.skf` files do not contain the basis functions, so there are two ways:

```bash
# exact: by quadrature of the basis functions; wfc/ holds the radial functions sktwocnt used for these .skf
python ../dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat --lat lattice.dat --geo geo.gen \
       --soc dftb_in_spin_blocks.hsd --rmatrix wfc --wfc wfc --formfactor --mesh 12 12 1
# approximate, without the basis functions: X_ij(R) = (tau_i + tau_j + R)/2 S_ij(R) (no on-site dipoles)
python ../dftb2wtb.py ... --rmatrix mulliken
```

`--wfc` takes either a folder of skprogs radial grids (`<species>/<species>_<n><l>.dat`, as `wfc/` here, see
`wfc/README.md`) or a `wfc.<set>.hsd` file of DFTB+'s waveplot tool. DFTB+ itself has no option that writes
these files: they come with the Slater-Koster set or from whoever generated it. The overlap of the functions
is printed against DFTB+'s S(R).

## Bands with WanTiBEXOS

`../wtb/input.dat` reads `dftb.ham` (`DFT= S`) and `../wtb/kpoints.dat` (Γ–M–K–Γ): copy `dftb.ham` and `basis_set-SOC` into
`../wtb/` and run `wtb.x < input.dat` there.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `--version` | — | show the version and exit |
| `--spin` | sp\|np | Calculation type: np (spin unpolarized) or sp (spin polarized, needs --ham-s2) |
| `--ham-s1` | HAM_S1 | Real-space Hamiltonian written by DFTB+ (hamreal1.dat); for --spin sp, the spin-up channel |
| `--ham-s2` | HAM_S2 | Real-space Hamiltonian of the spin-down channel (hamreal2.dat); required with --spin sp only |
| `--overlap` | OVERLAP | Real-space overlap written by DFTB+ (overreal.dat) |
| `--lat` | LAT | File with the three lattice vectors of the cell (Angstrom), one per line |
| `--ef` | EF | Fermi energy in eV written in the header of dftb.ham [0.0] |
| `--sc` | SC | Scissor operator in eV written in the header of dftb.ham [0.0] |
| `--geo` | GEO | DFTB+ geometry (.gen) used to write basis_set-NP/SP [geo_end.gen, else geo.gen, next to --ham-s1; without it the basis file is skipped] |
| `--soc` | HSD | Add the spin-orbit coupling of DFTB+ and write a SOC file (2n x 2n, spin up block first): HSD is the dftb_in.hsd of the SOC run, or any file with its SpinOrbit block (xi of each shell, Hartree unless [eV]; Dual = Yes\|No). Needs --spin np, the H(R) of the scalar run and the geometry (--geo) |
| `--rmatrix` | mulliken\|wfc | Also write dftb_r.dat, the position matrix &lt;i,0\|r\|j,R&gt; of the basis (BSE_CENTER_FILE). Two methods: mulliken: approximation X_ij(R) = (tau_i + tau_j + R)/2 S_ij(R) from the positions and DFTB+'s S(R); no extra file, but it leaves out the dipoles inside each atom (s-p, p-d on the same atom); wfc: exact, by quadrature of the basis functions; needs --wfc. Both need the geometry (--geo) |
| `--wfc` | FILE | For --rmatrix wfc and --formfactor: the basis functions of the Slater-Koster set, either (1) a folder with the radial functions sktwocnt used to make the .skf files (skprogs grid format: &lt;species&gt;/&lt;species&gt;_&lt;n&gt;&lt;l&gt;.dat, e.g. Mo/Mo_4d.dat; the exact orbitals), or (2) the wfc.&lt;set&gt;.hsd file of the Slater-Koster set (the basis functions, in the format of DFTB+'s waveplot tool). DFTB+ itself has no option that writes it: it comes with the Slater-Koster set (for mio, in the 'extras' of the set at dftb.org) or from whoever generated the .skf files (the confined atomic orbitals of the slateratom/skgen run of skprogs, written in the waveplot format). The overlap of these functions is checked against DFTB+'s S(R) (printed) |
| `--formfactor` | — | Also write dftb_ff.bin, the form factors &lt;i,0\|exp(iQ.r)\|j,R&gt; of the basis (BSE_FF_FILE), by bipolar quadrature of the basis functions; needs --wfc, --mesh and the geometry |
| `--mesh` | NGX NGY NGZ | --formfactor: the k-point mesh of the BSE (required with --formfactor) |
| `--ff-ecut` | FF_ECUT | --formfactor: exchange term up to hbar^2 G^2/2m &lt;= this, eV [100] |
| `--yes` | — | --formfactor: write the file even when it exceeds 1 GB |

## Validation

- Non-SCC (where the SOC term is exactly additive): the SOC bands of `dftb.ham` reproduce those of
  DFTB+ to 5e-4 eV (the 3 decimals of `band.out`), with `Dual = Yes` and with `Dual = No`.
- SCC: H(R) of the converged scalar run + SOC against DFTB+'s self-consistent SOC run: within 0.011 eV
  (DFTB+ also lets the density relax with SOC); spin splitting of the top valence band at K
  0.131 eV (interface) and 0.130 eV (DFTB+).
