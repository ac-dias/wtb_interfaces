# Quantum ESPRESSO + PAOFLOW — `paoflow2wtb.py`

PAOFLOW projects the Kohn–Sham states of a pw.x run onto pseudo-atomic orbitals (PAO), keeps the well projected states (projectability $\ge$ `--pthr`), builds $H(\mathbf{k})$ on the full grid of the nscf run and Fourier transforms it. `paoflow2wtb.py` runs PAOFLOW on the save directory and writes the model in both forms WanTiBEXOS reads:

-   `<seed>-NP.dat`: orthogonal (Löwdin) basis, `DFT= W`;

-   `tb-NP.dat` with `basis_set-NP`: `DFT= S` with $S(\mathbf{R})=\delta_{\mathbf{R}0}\,\mathbb 1$;

(`-SOC` in place of `-NP` for a fully relativistic run)

plus `<seed>_r.dat` (the orbital centres on the diagonal of $\mathbf{R}=0$) and `<seed>-info.txt` (projectability and checks).

**Peculiarities.**

-   Run the nscf on the full grid (`nosym`, `noinv`) with enough empty bands for the projectability filter.

-   `--configuration`: `minimal` (the pseudo-wavefunctions of the UPF files), `standard` or `extended` (PAOFLOW’s BASIS library).

-   Runs in PAOFLOW’s environment (own MPI); `--npool` parallelizes over k.

-   Orbitals in QE’s numbering, named as in Sec. [Real spherical harmonics and orbital names](../conventions.md#sec-lm).

-   SOC (fully relativistic pw.x run: `noncolin`, `lspinorb`, FR pseudopotentials; detected from the XML). PAOFLOW’s orbitals are then the spinors $|j,m_j\rangle$ of `calc_ylmg_so`: for each $(n,l)$ shell the $j=l-\frac12$ and then the $j=l+\frac12$ states, $m_j$ ascending, built from PAOFLOW’s complex harmonics $Y_{l0}=r_1$, $Y_{lm}=(r_{2m}+ir_{2m+1})/\sqrt2$, $Y_{l,-m}=(-1)^m(r_{2m}-ir_{2m+1})/\sqrt2$ over QE’s real harmonics $r$. With $|\chi_J\rangle=\sum_a C_{aJ}|r_a\sigma\rangle$ the interface writes $H_{lm}=CH_JC^\dagger$ in spin blocks (all orbitals $\uparrow$, then all $\downarrow$), s to f shells. PAOFLOW’s own `j_to_lm_hamiltonian` (3.0.0) is *not* used: its Clebsch–Gordan signs differ from those spinors, and its “lm” orbitals mix the spin between shells (MoS$_2$: spin-flip hoppings of 1.7 eV between Mo s and S p; $\le 0.02$ eV off site with $C$). The bands are the same either way; the spin character is not.

-   Time reversal: PAOFLOW’s projected model splits the Kramers pairs by a few meV (8 meV in MoS$_2$). For a non-magnetic run the interface imposes it, $H(\mathbf{R})\to\frac12(H+THT^{-1})$ with $T=-i\sigma_yK$ (real orbitals: $H_{\uparrow\uparrow}\leftrightarrow H_{\downarrow\downarrow}^*$, $H_{\uparrow\downarrow}\leftrightarrow -H_{\downarrow\uparrow}^*$), and prints the change; `--no-tr-sym` keeps the model as it is.

-   Order of the SOC files: `tb-SOC.dat` (`DFT= S`) and `basis_set-SOC` keep the spin blocks; `<seed>-SOC.dat` and `<seed>_r.dat` (`DFT= W`) alternate the spin of each orbital (orbital 1 $\uparrow$, orbital 1 $\downarrow$, …), the order of Wannier90’s spinor models, which `wtb.x` assumes for `DFT= W` in its spin operators; their basis file is `basis_set-SOC-W`.

-   `--nonortho`: PAOFLOW’s model is in the Löwdin orbitals $|w\rangle=|\phi\rangle S^{-1/2}$ of its pseudo-atomic orbitals $|\phi\rangle$, $S_{ij}(\mathbf{k})=\langle\phi_{i\mathbf{k}}|\phi_{j\mathbf{k}}\rangle$ (`ortho_atwfc_k`). With `--nonortho` the `DFT= S` file holds the model in the PAO themselves: $H_{\rm PAO}(\mathbf{k})=S^{1/2}H(\mathbf{k})S^{1/2}$ and the overlap $S(\mathbf{R})$ of the PAO (Fourier transform of $S(\mathbf{k})$ from `calc_atwfc_k` on the grid, minimal images as $H$). WanTiBEXOS reads a real $S$: its real part, and for SOC its spin-independent part $\mathrm{Re}\,\frac12(S_{\uparrow\uparrow}+S_{\downarrow\downarrow})\otimes\mathbb 1$ (PAOFLOW gives one state of each $j=l+\frac12$ shell the radial function of $j=l-\frac12$; the dropped part, $5\times10^{-3}$ in MoS$_2$, is printed); $H_{\rm PAO}$ is built with that same $S$, so the bands on the grid are PAOFLOW’s ($10^{-13}$ eV). Off the grid the PAO model interpolates differently: in MoS$_2$ the valence is closer to pw.x (0.021 against 0.036 eV with the Löwdin model). The `DFT= W` file stays orthogonal.

-   `--formfactor`: the form factors of the orbitals of the tight-binding files, the Löwdin orbitals or, with `--nonortho`, the PAO ($F(\mathbf{R};0)=S(\mathbf{R})$ of the file). For SOC the orbitals are spinors in the $lm\times$spin basis of `tb-SOC.dat`; $e^{i\mathbf Q\cdot\mathbf r}$ does not act on the spin, so $F_{mn}(\mathbf{R};\mathbf Q)=\sum_s\langle w_{m,s},\mathbf 0|e^{i\mathbf Q\cdot\mathbf r}|w_{n,s},\mathbf{R}\rangle$, the two spinor components integrated one after the other ($2n$ orbitals, the order of `tb-SOC.dat`: use the file with it, not with the `DFT= W` file, whose spin alternates). With `--nonortho` and SOC the file has $S=S_{\rm spatial}\otimes\mathbb 1$, and the form factors are $F_{\rm spatial}\otimes\mathbb 1$ of the spatial part of each orbital (the mean of its own spin component in the two spin blocks). MoS$_2$ SOC (6×6×1, `--mesh 3 3 1`): $F_{nm}(-\mathbf{R};-\mathbf Q)=e^{i\mathbf Q\cdot\mathbf{R}}F_{mn}(\mathbf{R};\mathbf Q)^*$ to 1e-8; $F(\mathbf{R};0)=\delta$ to 2.3e-4 (Löwdin spinors, 73 lattice vectors, 14 min serial); $F(\mathbf{R};0)=S(\mathbf{R})$ of `tb-SOC.dat` to 3.6e-3 with `--nonortho` (the aliasing of the 6×6 mesh in $S(\mathbf{R})$; 37 lattice vectors, 40 s).

-   Not available: collinear spin polarization (`nspin = 2`).

**Validation.** Si: $H(\mathbf{k})$ equal to PAOFLOW’s and bands equal to pw.x’s. MoS$_2$ fully relativistic (pslibrary FR, $6\times6\times1$): bands of `tb-SOC.dat` and `<seed>-SOC.dat` equal ($10^{-13}$ eV); against pw.x on $\Gamma$–M–K–$\Gamma$ (off the grid) 0.036 eV in the valence, splitting of the top valence band at K 0.1460 eV in both, gap 1.7106 eV in both; Kramers pairs exact; Mo 4p on-site $H_{\uparrow\uparrow}=\frac{\xi}{2}L_z$ with $\xi=1.71$ eV and spin $\uparrow$ along $+z$.

## Options of `paoflow2wtb.py`

--8<-- "paoflow2wtb.md"
