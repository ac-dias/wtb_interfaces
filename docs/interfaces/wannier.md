# Wannier90 — `wannier2wtb.py`

Wannier90 writes the Hamiltonian of the Wannier functions, `seedname_hr.dat`, in an orthogonal basis. `wannier2wtb.py` adds the WanTiBEXOS header (`DFT= W`) and writes `basis_set-<TYPE>` from the projections and centres of `seedname.wout`; `seedname_r.dat` (`write_rmn = .true.`) is Wannier90’s own position matrix, used as it is.

**Peculiarities.**

-   Spinor models (`spinors = true`): type `SOC`, read from `spinor_projections` of `seedname.nnkp` or `spinors` of `seedname.win` (`--type` forces it). Wannier90 alternates the spin per projection, and the basis file follows that order.

-   The `mr` of the Wannier90 projections is converted to the $(l,m)$ convention of Sec. [Real spherical harmonics and orbital names](../conventions.md#sec-lm).

-   Spin-polarized models (`--down`): Wannier90 treats the two spin channels in two separate runs (pw2wannier90 with `spin_component = 'up'` and `'down'`), one seedname each. `wannier2wtb.py seed_up --down seed_dn` writes `PREFIX-SP.dat` with the WanTiBEXOS header of type `SP` followed by the `hr.dat` of the up channel and then the one of the down channel, which is the layout `wtb.x` reads for `DFT= W` (each channel with its own `num_wann` and $\mathbf{R}$ vectors, joined in spin blocks); `basis_set-SP` (up functions, then down) and, with both `_r.dat` files, the block-diagonal `PREFIX-SP_r.dat`. `PREFIX` is the common part of the two seednames (`-o` to choose it). The two runs must share the lattice. With `--formfactor`, `PREFIX-SP_ff.bin` holds the $n_\uparrow + n_\downarrow$ functions in the same order: the form factors of each channel's plots on the up–up and down–down blocks, zero between the spins. Both runs need the plot settings below on the same density grid, and the `.win` of the down run needs `spin = down` (Wannier90 plots from `UNKnnnnn.1` otherwise; checked by the interface).

-   The `use_ws_distance` corrections are not applied.

-   `--formfactor` integrates the Wannier functions plotted by Wannier90 (`wannier_plot`, `xcrysden`, `wannier_plot_mode = crystal`, a supercell that holds every function); real Wannier functions only (NP and SP models).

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

**Validation.** GaAs (spinless and spinor); SP: synthetic two-run model (different number of functions and $\mathbf{R}$ vectors per channel), bands of `wtb.x` equal to the two channels together; SP form factors: synthetic plotted functions, the two spin blocks of `PREFIX-SP_ff.bin` equal to the NP files of each run.

## Options of `wannier2wtb.py`

--8<-- "wannier2wtb.md"
