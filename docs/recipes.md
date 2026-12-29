# Recipes { #sec-recipes }

`recipes/` has one worked example per interface, all on the **MoS$_2$ monolayer** ($a=3.16$ Å, S at $\pm1.586$ Å from the Mo plane, 20 Å of vacuum where the code needs it; YAeHMOP keeps $a=3.163$ Å, the one of its fitted parameters), with PBE+SOC wherever the code and the interface allow it and PBE without SOC otherwise. Each recipe folder contains

-   the inputs of the code and an example PBS job script (`run_*.pbs`; the lines that make the code available on your machine must be adapted);

-   a copy of the converter (`<interface>.py`, the same as in `source/`);

-   `out-interface/`, where the converter writes;

-   `wtb/` with the WanTiBEXOS input `input.dat` and the k path `kpoints.dat` ($\Gamma$–M–K–$\Gamma$);

-   a `README.md` with every step and the option table of the converter.

## The common last step: bands with WanTiBEXOS

Every recipe ends by copying the model to `wtb/` and running `wtb.x`:

```bash
cp out-interface/<model file> out-interface/basis_set-<TYPE> wtb/
cd wtb
wtb.x < input.dat
```

with an input such as

```text
NTHREADS= 4
SYSDIM= "2D"
DFT= S
PARAMS_FILE= "openmx-SOC.dat"
BASIS_SET= "basis_set-SOC"
KPATH_FILE= "kpoints.dat"
OUTPUT= "./out/"
CALC_DATA= "./out/"
BANDS= T
```

(`DFT= W` for the Wannier90 and PAOFLOW-W models; `PARAMS_FORMAT= "binary"` for a binary file: `siesta2wtb.py` by default, the other `DFT= S` interfaces with `--format binary`). The k path lists the segments as *pairs* of points (start and end), so $\Gamma$–M–K–$\Gamma$ is 6 lines after the number of lines and the points per segment:

```text
6
100
0.00000000 0.00000000 0.00000000 G
0.50000000 0.00000000 0.00000000 M

0.50000000 0.00000000 0.00000000 M
0.33333333 0.33333333 0.00000000 K

0.33333333 0.33333333 0.00000000 K
0.00000000 0.00000000 0.00000000 G
```

The bands land in `wtb/out/` (`bands.dat`, `gap-kpath.dat`, `cbm_vbm-kpath.dat`, `KLABELS.dat`). If `wtb.x` crashes at start-up, use `ulimit -s unlimited` and `export KMP_STACKSIZE=500mb`. To use the position matrix or the form factors in a BSE run, copy `*_r.dat`/`*_ff.bin` next to the input and add `BSE_CENTER_FILE=`/`BSE_FF_FILE=`.

Below, only the steps before this one are given; each README has the details.

## FHI-aims without the patch (`recipes/aims2wtb`, PBE, NP)

```bash
cd aims/1_hk
python3 ../../aims2wtb.py --kpoints --nk 12 12 1 --shift   # k-points_for_FHI.dat (13x13x1)
#  paste its "output band" lines into control.in, with
#  output hamiltonian_matrix / output overlap_matrix   (already done)
qsub run_aims.pbs                                         # KS_*_matrix.band_<i>.kpt_1.out
cd ../../out-interface
python3 ../aims2wtb.py --wtb --nk 12 12 1 --shift --directory ../aims/1_hk
cd ../aims/2_bands && qsub run_aims.pbs                   # reference bands band100*.out
```

Model: `fhi_tb.ham`. The mesh of `--wtb` must be the one of `--kpoints`.

## FHI-aims with the patch (`recipes/aims2wtb-patch`, PBE+SOC)

```bash
cd aims/1_realspace && qsub run_aims.pbs       # patched FHI-aims: realspace-hs-soc.out
cd ../../out-interface
python3 ../aims2wtb.py --realspace realspace-hs-soc.out --directory ../aims/1_realspace
cd ../aims/2_bands && qsub run_aims.pbs        # band100*.out (SOC), band100*.out.no_soc
```

Model: `aims-SOC.dat`; `--no-soc` gives `aims-NP.dat`. `control.in` has `include_spin_orbit non_self_consistent`, `calculate_all_eigenstates`, `output realspace_hs_soc`, and `output basis` and `output h_s_matrices` for the optional `--rmatrix` and `--formfactor`.

## CRYSTAL (`recipes/crystal2wtb`, PBE+SOC of the ECPs)

```bash
cd crystal && qsub run_crystal.pbs     # 1c SCF, properties (FGRED, OVERLAP, BASISSET); 2c reference
cd ../out-interface
python3 ../crystal2wtb-soc.py ../crystal/mos2_1c.prop.out ../crystal/mos2_1c.d12   # PySCF Python
python3 ../crystal2wtb.py -f ../crystal/mos2_1c.prop.out                            # without SOC
```

Model: `crystal-SOC.dat`. The Mo ECP is written in full with `INPSOC INTERNAL`; the 2c reference (`TWOCOMPON SOC 2NDVARIAT`) needs the band range within the number of AOs and no `NEWK`.

## DFTB+ (`recipes/dftb2wtb`, SCC+SOC)

Run DFTB+ with `WriteRealHS = Yes` (scalar run; for the converged $H$, a second run with `ReadInitialCharges = Yes`), then

```bash
python3 ../dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat \
        --lat lattice.dat --geo geo_end.gen --soc dftb_in.hsd
```

Model: `dftb.ham` (type `SOC`); the inputs and Slater–Koster parameters are in `dftb2wtb/dftb/`. Validated.

## OpenMX (`recipes/openmx2wtb`, PBE+SOC)

```bash
cd openmx && qsub run_openmx.pbs      # HS.fileout on: mos2_soc.scfout
cd ../out-interface
python3 ../openmx2wtb.py ../openmx/mos2_soc.scfout --rmatrix --formfactor --mesh 12 12 1
```

Model: `openmx-SOC.dat`, with `openmx-SOC_r.dat` and `openmx-SOC_ff.bin`. Set `DATA.PATH` in the input.

## ABACUS (`recipes/abacus2wtb`, PBE+SOC)

```bash
cd abacus && qsub run_abacus.pbs      # out_mat_hs2 1 12, out_mat_r 1
cd ../out-interface
python3 ../abacus2wtb.py ../abacus --rmatrix --formfactor --mesh 12 12 1
```

Model: `abacus-SOC.dat`. Fully relativistic PseudoDojo pseudopotentials and their DZP orbitals in `abacus/pp_orb/`.

## PySCF (`recipes/pyscf2wtb`, PBE+SOC of the GTH potentials)

```bash
cd pyscf && qsub run_pyscf.pbs        # KGKS, gth-pbe-soc, with_soc; pyscf2wtb.export(...)
```

The script writes `out-interface/pyscf-SOC.dat`, `basis_set-SOC` and `pyscf-SOC_r.dat`. The two-component run is expensive: ask for many cores and memory; check the printed aliasing.

## Quantum ESPRESSO + PAOFLOW (`recipes/paoflow2wtb`)

```bash
cd qe && qsub run_qe_paoflow.pbs      # pw.x scf + nscf (full grid), then PAOFLOW + converter
#   python3 paoflow2wtb.py ../qe/tmp/mos2.save    (inside the job, PAOFLOW's environment)
```

Outputs: `paoflow-<TYPE>.dat` (`DFT= W`), `tb-<TYPE>.dat` + `basis_set-<TYPE>` (`DFT= S`), `paoflow_r.dat`, `paoflow-info.txt` (fully relativistic run: `<TYPE>` = SOC). Validated: bands of `wtb.x` from `tb-SOC.dat` against pw.x at the 300 k-points of Γ–M–K–Γ: 0.0098 eV in the valence within 3 eV of the VBM, 0.025 eV in the lowest two conduction bands; splitting of the top valence band at K 0.1460 eV and gap 1.7119 eV in both (`bands_compare.png`).

## Quantum ESPRESSO + Wannier90 (`recipes/wannier2wtb`, PBE+SOC)

```bash
cd qe && qsub run_qe_wannier.pbs      # pw.x scf, nscf, wannier90 -pp, pw2wannier90, wannier90
cd ../out-interface
for f in mos2.win mos2.wout mos2_hr.dat mos2.nnkp mos2_r.dat; do ln -sf ../qe/$f .; done
python3 ../wannier2wtb.py mos2 --efermi <E_F of scf.out>
```

Model: `mos2-SOC.dat` (`DFT= W`); `mos2_r.dat` is the `BSE_CENTER_FILE`. Set `dis_froz_max` from the band energies of `nscf.out` and check the spreads and interpolated bands before converting.

## SIESTA (`recipes/siesta2wtb`, PBE+SOC)

```bash
cd siesta-dft && qsub run_siesta.pbs  # Spin spin-orbit, SaveHS true
python3 ../siesta2wtb.py calc.fdf --rmatrix
mv tb-soc* basis_set-soc system-info-soc.txt ../out-interface/
```

Model: `tb-soc.bin` (binary, `PARAMS_FORMAT= "binary"`). The relativistic pseudopotentials (`rel`) are needed for SOC; the `*.ion.xml` must be next to the fdf. Without sisl: `python3 ../siesta2wtb-hsx.py calc.HSX -o ../out-interface` writes `siesta-SOC.dat` (add `--rmatrix` for `siesta-SOC_r.dat`).

## HONPAS (`recipes/honpas2wtb`, HSE06+SOC)

```bash
cd honpas-dft && qsub run_honpas.pbs  # HSE06, Spin spin-orbit, SaveHS true
python3 ../honpas2wtb-hsx.py calc.HSX -o ../out-interface --name honpas --rmatrix --formfactor --mesh 12 12 1
```

Model: `honpas-SOC.dat`. The position matrix and form factors use the Gaussian fits of `nao2gto_fit.yml`. Inputs only: not run yet.

## YAeHMOP (`recipes/yaehmop2wtb`, extended Hückel+SOC)

Needs YAeHMOP from the fork [`github.com/ac-dias/yaehmop`](https://github.com/ac-dias/yaehmop).

```bash
cd yaehmop
yaehmop --soc MoS2_soc.dat MoS2.bind MoS2_params.dat > yaehmop.log
python3 ../yaehmop2wtb.py MoS2.bind -o ../out-interface --rmatrix --params MoS2_params.dat
```

Model: `huckel-SOC.dat`, with `huckel-SOC_r.dat`. Expected: gap 2.268106 eV, splitting at K 165.0 meV; `run_recipe.sh` runs everything. The executable is `yaehmop` (not `bind`, a bash built-in).

## CP2K (`recipes/cp2k2wtb`, PBE, NP)

```bash
cd cp2k && qsub run_cp2k.pbs          # &KPOINTS + KS_CSR_WRITE/S_CSR_WRITE REAL_SPACE T
cd ../out-interface
python3 ../cp2k2wtb.py ../cp2k/mos2_np.out --rmatrix --formfactor --mesh 12 12 1
```

Model: `cp2k-NP.dat`. The k mesh is full (`SYMMETRY F`, `FULL_GRID T`); the basis must be printed in the log (`&PRINT &KINDS BASIS_SET T`).

## Gaussian 16 (`recipes/gaussian2wtb`, PBE, NP)

```bash
cd gaussian && qsub run_gaussian.pbs  # g16 with iop(3/33=4), 5D 7F; formchk
cd ../out-interface
python3 ../gaussian2wtb.py ../gaussian/mos2.fchk ../gaussian/mos2.log --overlap quadrature --rmatrix
```

Model: `gaussian-NP.dat`. Add `--formfactor --mesh 12 12 1` for the form factors.

## GPAW (`recipes/gpaw2wtb`, PBE, NP; `recipes/gpaw2wtb-soc`, PBE+SOC)

```bash
cd gpaw && qsub run_gpaw.pbs          # LCAO dzp, no point-group symmetry: mos2.gpw
cd ../out-interface
gpaw-python ../gpaw2wtb.py ../gpaw/mos2.gpw --rmatrix
```

Model: `gpaw-NP.dat`. In `gpaw2wtb-soc` the GPAW script itself calls `gpaw2wtb.export(..., soc=True)` and writes `gpaw-SOC.dat`, plus GPAW’s SOC eigenvalues on the mesh as reference; run it *serially*.

## Turbomole (`recipes/turbomole2wtb`, PBE+SOC, two-component riper)

```bash
cd turbomole && qsub run_riper.pbs     # control is complete (basis, SO-ECP of Mo): no define needed
cd ..
python3 turbomole2wtb.py turbomole -o out-interface --rmatrix   # Python with PySCF
```

Model: `turbomole-SOC.dat` (spin up block first). The converter prints $\max|C^\dagger SC-1|$ and the difference to riper’s eigenvalues at $\Gamma$ (off the mesh); `turbomole/bands2c.xyz` is riper’s band path, the reference. Validated: WanTiBEXOS bands = riper’s within $3\times10^{-3}$ eV.

## phonopy (`recipes/phonopy2wtb`, phonons)

```bash
cd out-interface
python3 ../phonopy2wtb.py ../phonopy/phonopy_disp.yaml --fc ../phonopy/FORCE_CONSTANTS \
    -o tb_phonon.dat --basis-out basis_phonon.dat \
    --band '0 0 0  1/2 0 0  1/3 1/3 0  0 0 0' --band-points 100 \
    --kpath-out kpoints_phonon.dat --ref-out bands_phonopy_ref.dat --check
cp tb_phonon.dat kpoints_phonon.dat ../wtb/ && cd ../wtb && wtb.x < input.dat
cd .. && python3 compare_bands.py wtb/out/bands.dat out-interface/bands_phonopy_ref.dat \
    --nocpf 3 --klabels 'G M K G' -o bands_compare.png
```

`wtb/input.dat` has `NOCPF= 3`; `run_recipe.pbs` runs all the steps. Validated (1.0$\times10^{-4}$ THz$^2$).
