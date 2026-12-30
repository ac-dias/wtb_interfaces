# Wannier90 — `wannier2wtb.py`

Wannier90 writes the Hamiltonian of the Wannier functions, `seedname_hr.dat`, in an orthogonal basis. `wannier2wtb.py` adds the WanTiBEXOS header (`DFT= W`) and writes `basis_set-<TYPE>` from the projections and centres of `seedname.wout`; `seedname_r.dat` (`write_rmn = .true.`) is Wannier90’s own position matrix, used as it is. For a layer (one k point along $z$) use [`--rmat-2d`](#position-matrix-of-a-layer-rmat-2d).

**Peculiarities.**

-   Spinor models (`spinors = true`): type `SOC`, read from `spinor_projections` of `seedname.nnkp` or `spinors` of `seedname.win` (`--type` forces it). Wannier90 alternates the spin per projection, and the basis file follows that order.

-   The `mr` of the Wannier90 projections is converted to the $(l,m)$ convention of Sec. [Real spherical harmonics and orbital names](../conventions.md#sec-lm).

-   Spin-polarized models (`--down`): Wannier90 treats the two spin channels in two separate runs (pw2wannier90 with `spin_component = 'up'` and `'down'`), one seedname each. `wannier2wtb.py seed_up --down seed_dn` writes `PREFIX-SP.dat` with the WanTiBEXOS header of type `SP` followed by the `hr.dat` of the up channel and then the one of the down channel, which is the layout `wtb.x` reads for `DFT= W` (each channel with its own `num_wann` and $\mathbf{R}$ vectors, joined in spin blocks); `basis_set-SP` (up functions, then down) and, with both `_r.dat` files, the block-diagonal `PREFIX-SP_r.dat`. `PREFIX` is the common part of the two seednames (`-o` to choose it). The two runs must share the lattice. With `--formfactor`, `PREFIX-SP_ff.bin` holds the $n_\uparrow + n_\downarrow$ functions in the same order: the form factors of each channel's plots on the up–up and down–down blocks, zero between the spins. Both runs need the plot settings below on the same density grid, and the `.win` of the down run needs `spin = down` (Wannier90 plots from `UNKnnnnn.1` otherwise; checked by the interface).

-   The `use_ws_distance` corrections are not applied.

-   `--formfactor` integrates the Wannier functions plotted by Wannier90 (`wannier_plot`, `xcrysden`, `wannier_plot_mode = crystal`, a supercell that holds every function); real Wannier functions only (NP and SP models). With `--ff-unk` it builds them from the `UNK` files and `seedname.chk` instead: spinor (`SOC`) models too, see [below](#form-factors-without-plots-ff-unk).

## Form factors without plots: `--ff-unk`

The plots of Wannier90 keep one real function per orbital, which is not enough for spinors. With `--ff-unk` the interface builds the Wannier functions itself, complex and with their spin components $s$,

$$w_{ns}(\mathbf r)=\frac1{N_k}\sum_{\mathbf k}\sum_m \left[U^{\mathrm{opt}}(\mathbf k)\,U(\mathbf k)\right]_{mn}e^{i\mathbf k\cdot\mathbf r}\,u_{m\mathbf k s}(\mathbf r),\qquad
F_{mn}(\mathbf R;\mathbf Q)=\sum_s\int w_{ms}^*(\mathbf r)\,e^{i\mathbf Q\cdot\mathbf r}\,w_{ns}(\mathbf r-\mathbf R)\,d^3r,$$

from the periodic parts $u$ in the `UNK` files and the rotations in `seedname.chk`. No plots are needed and there are no phases to recover; `seedname_r.dat`, if present, is only compared with the dipoles of the functions.

| file | from |
|---|---|
| `UNKnnnnn.1` (`.2` with `spin = down`; `.NC` for spinors), unformatted | VASP: `LWRITE_UNK = .TRUE.` with `LWANNIER90 = .TRUE.`; pw2wannier90: `write_unk = .true.`, `reduce_unk = .false.` |
| `seedname.chk`, `.wout`, `_hr.dat`, `_r.dat`, `.nnkp` | the Wannier90 run on the `.mmn`, `.amn`, `.eig` **of that same run** |

```
wannier2wtb.py wannier90 --efermi EF --formfactor --mesh 36 36 1 --ff-unk --ff-save
```

**Other k meshes.** The form factors depend on the k mesh of the BSE, the Wannier functions do not. `--ff-save` writes them to `seedname_wf.bin`, a few GB where the `UNK` files take tens of GB, and `--ff-load` computes the form factors of any other `--mesh` (or `--ff-ecut`, `--ff-radius`) from that file, without the `UNK` files:

```
wannier2wtb.py wannier90 --formfactor --ff-only --mesh 48 48 1 --ff-load
```

A mesh that divides the one of a `_ff.bin` needs no new file. `seedname_wf.bin` belongs to one wannierization: it carries a checksum of `seedname_hr.dat`, and `--ff-load` stops if they do not match. A new wannierization (other windows, projections) needs the `UNK` files again.

**Layout of `seedname_wf.bin`** (little-endian, Fortran `access='stream'`): `character(8)` `'WTBWF001'`; `integer(4)` nw, ns (spin components), mesh(3) (cells of the supercell), M(3) (grid points per cell); `character(32)` checksum; `real(8)` lat(3,3) (lat(:,i) = $\mathbf a_i$, Å), tau(3,nw) (centres, Å), norms(nw); `complex(4)` w(M3·mesh3, M2·mesh2, M1·mesh1, ns, nw), normalised.

**Notes.**

-   `--ff-nproc N` shares the $\mathbf{R}$ vectors among N processes (set `OMP_NUM_THREADS=1`); the file is the same, byte for byte.
-   The k mesh of the wannierization must be complete and Gamma-centred. `exclude_bands` is supported.
-   The functions have the period of the supercell of that mesh, so each pair of functions is taken at its nearest image only (shared between equally near ones). The plots route does not do this: with functions wide for the supercell and `wannier_plot_supercell` equal to the k mesh it counts some tails twice.
-   The `UNK` files of VASP hold the pseudo wave functions, without the PAW augmentation. The functions are normalised, but the printed `max |F(R;0) - delta|` and the difference of the dipoles from `seedname_r.dat` show what is missing; expect more for localized d and f states (Ni d in NiO2: the pseudo functions have only 30% of the norm, and overlaps up to 0.10 remain), whose form factors are then approximate.

## Position matrix of a layer: `--rmat-2d`

Wannier90 obtains $\mathbf{r}$ from the overlaps between neighbouring k points. A layer has a single k point along $z$, so the neighbour is the point itself displaced by $b = 2\pi/c$, and the $z$ between two different functions is written as

$$z^{\rm W90}_{mn}(\mathbf{R}) = \frac{1}{b}\,\langle m\mathbf{0}|\sin(bz)|n\mathbf{R}\rangle \simeq \cos(bz_0)\, z_{mn}(\mathbf{R}),$$

with $z_0$ the height of the layer in the cell. For a layer at the middle of the cell ($z_0 = c/2$) **every $z$ dipole between different functions has the wrong sign**; at $z_0 = c/4$ they vanish. The centres may also fall in different periodic images (some at $z$, others at $z - c$): `wtb.x` then warns that they span more than half of the cell. Both spoil the out-of-plane response ($zz$, $xz$, $yz$); $x$ and $y$ are not affected.

```
wannier2wtb.py wannier90 --efermi EF --rmat-2d
```

writes `seedname_r2d.dat`, in the layout of `seedname_r.dat`, to be used in its place:

```
BSE_CENTER_FILE= "wannier90_r2d.dat"
```

It repeats the calculation of Wannier90 from the overlaps, with the origin of each pair at the midpoint of its two centres,

$$z_{mn}(\mathbf{R}) = \frac{i}{2b}\left[e^{ib\bar z}\langle m\mathbf{0}|e^{-ibz}|n\mathbf{R}\rangle - e^{-ib\bar z}\langle m\mathbf{0}|e^{ibz}|n\mathbf{R}\rangle\right],\qquad \bar z = \tfrac12(z_m+z_n),$$

which is allowed because the functions are orthogonal, and with all the centres in one contiguous layer. $x$ and $y$ are copied. What remains is the finite difference in $b$, of relative order $(b\,\Delta z)^2/6$, with $\Delta z$ the extent of the functions around $\bar z$: it decreases with the vacuum.

-   **Files:** `seedname.mmn`, `seedname.chk`, `seedname.wout` and `seedname_r.dat` of the same run (no `UNK` files, no new run). The interface first reproduces the $z$ of `seedname_r.dat` with Wannier90's own formula, and stops if it differs by more than 1e-4 Å.
-   **Conditions:** $\mathbf a_3$ along $z$, one k point along it; NP and SOC models. Not with `--down`.
-   With `--formfactor` the corrected dipoles are also the ones compared with the functions, and the ones that fix the phases of the plots.
-   The original `seedname_r.dat` is not changed. A layer placed at $z = 0$ before the DFT run does not have the problem.

## Spin-polarized models, step by step

Wannier90 does not treat the two spins of a collinear calculation together: each channel is a separate run with its own seedname, and `wannier2wtb.py` joins the two into one `SP` file (Quantum ESPRESSO shown here; any code with a pw2wannier90-like interface works the same way).

**1. Quantum ESPRESSO (collinear, spin polarized).** `scf.in` and `nscf.in` with `nspin = 2` and `starting_magnetization(i)` on the magnetic species; the nscf on the full k mesh, as for any Wannier90 run. The Fermi level of the scf goes to `--efermi`.

**2. Wannier90, one seedname per channel** (e.g. `fe_up`, `fe_dn`). The two `.win` files must share the lattice; use the same projections and `num_wann` in both (the interface warns otherwise: the channels would describe different orbitals, with no one-to-one up/down pairs). In each:

```
write_hr = .true.
write_rmn = .true.        ! position matrix for the BSE (optional)
use_ws_distance = .false. ! WanTiBEXOS does not apply seedname_wsvec.dat
```

and, in `fe_dn.win` only, `spin = down` (needed for `--formfactor`, see below). Then, for each channel:

```bash
wannier90.x -pp fe_up
pw2wannier90.x < pw2wan_up.in    # seedname = 'fe_up', spin_component = 'up'
wannier90.x fe_up

wannier90.x -pp fe_dn
pw2wannier90.x < pw2wan_dn.in    # seedname = 'fe_dn', spin_component = 'down'
wannier90.x fe_dn
```

**3. Interface.**

```bash
python3 wannier2wtb.py fe_up --down fe_dn --efermi E [-o fe]
```

The positional seedname is the up run, `--down` the down run; `-o` sets the prefix of the outputs (default: the common part of the two seednames, here `fe`). It writes:

| File | Content |
|---|---|
| `fe-SP.dat` | header of type `SP`, then the `hr.dat` of the up channel and the `hr.dat` of the down channel (`PARAMS_FILE`) |
| `basis_set-SP` | the up functions (spin 1), then the down ones (spin −1): centre, species, $l$, $m$, orbital name |
| `fe-SP_r.dat` | with both `_r.dat`: the block-diagonal position matrix, same order, on the union of the $\mathbf{R}$ (`BSE_CENTER_FILE`) |
| `fe-SP_ff.bin` | with `--formfactor --mesh ...`: the form factors of each channel on its own spin block, zero between the spins (`BSE_FF_FILE`) |

The menu (`wtb_interfaces.py`, Wannier90 entry) asks whether the model is SP and for the two seednames.

**Form factors (`--formfactor`).** Both runs need the plot settings of the NP case (`wannier_plot = .true.`, `wannier_plot_format = xcrysden`, `wannier_plot_mode = crystal`, a `wannier_plot_supercell` that holds every function; `write_unk = .true.`, `reduce_unk = .false.` in pw2wannier90) on the same density grid. Wannier90 plots from `UNKnnnnn.1` unless the `.win` says `spin = down`, which makes it read `UNKnnnnn.2`: without it the plots of the down run would be built from the up states. The interface checks the `.win` of each run and stops if the keyword is wrong.

**4. WanTiBEXOS (`input.dat`).**

```
DFT= W
PARAMS_FILE= "fe-SP.dat"
BASIS_SET= "basis_set-SP"
BSE_CENTER_FILE= "fe-SP_r.dat"   ! for the BSE
BSE_FF_FILE= "fe-SP_ff.bin"      ! with --formfactor
```

`DFT= W` has no binary layout: `fe-SP.dat` is always text.

**Validation.** GaAs (spinless and spinor); SP: synthetic two-run model (different number of functions and $\mathbf{R}$ vectors per channel), bands of `wtb.x` equal to the two channels together; SP form factors: synthetic plotted functions, the two spin blocks of `PREFIX-SP_ff.bin` equal to the NP files of each run. `--ff-unk`: synthetic Bloch states of Gaussian functions with random rotations at each k, spinless and spinor, against the analytic form factors (1e-7); `--ff-load` gives the same file as `--ff-unk`, byte for byte. On real data (BN monolayer, VASP, 8 functions, 18×18 k points): equal to the plots route to 5e-5; dipoles of the functions equal to `seedname_r2d.dat` to 0.016 Å; largest overlap left by the missing PAW part 0.058; in the BSE of `wtb.x` (55×55) the two states of the degenerate first exciton are 0.02 meV apart, against 1.4 meV without form factors. Spinors on real data (MoS₂ and WS₂ monolayers, VASP with SOC, 22 functions, 16×16 k points): overlaps left 0.003 and 0.008, dipoles equal to `seedname_r2d.dat` to 0.014 and 0.018 Å. `--rmat-2d`: synthetic layer with exact dipoles at four heights in the cell (error 0.003 Å, against up to 0.8 Å in the dipoles of Wannier90, or a whole cell in the centres); a real 2D material (VASP, layer at the middle of a 25 Å cell): $z$ of Wannier90 reproduced to 7e-7 Å, the 756 dipoles above 0.02 Å all with the wrong sign, and in the BSE of `wtb.x` $xx$ and $yy$ unchanged while the $zz$ oscillator strength falls by a factor of 265.

## Options of `wannier2wtb.py`

--8<-- "wannier2wtb.md"
