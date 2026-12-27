# SIESTA — `siesta2wtb.py`

SIESTA (numerical atomic orbitals) saves $H(\mathbf{R})$ and $S(\mathbf{R})$ of every cell in the `.HSX` file (`SaveHS true`). `siesta2wtb.py` reads it with **sisl** from the `.fdf` of the run.

**Peculiarities.**

-   All spin types: unpolarized (`NP`), polarized (`SP`), non-collinear and spin–orbit (`SOC`), read from the run.

-   The model is written by default in the binary layout `WTBTB001` (`tb-<type>.bin`, read with `PARAMS_FORMAT= "binary"`); `--format text` writes `tb-<type>.dat`. The binary file holds only the non-zero elements, in single precision (the precision of the HSX itself).

-   The geometry of the HSX has no radial functions; the interface takes the atoms of the `.fdf`, with the basis of the `*.ion.xml` files written by SIESTA next to the run. These files are required by `--rmatrix` and `--formfactor`.

-   The output files go to the current folder; the names use lowercase `sp`/`soc`.

-   The script also writes `system-info-<type>.txt` (what sisl read).

**Validation.** Sn$_3$O$_4$: binary model; overlap of the quadrature against SIESTA’s $S$; $F(\mathbf{R};0)$ against $S$.

## Options of `siesta2wtb.py`

--8<-- "siesta2wtb.md"

## Without sisl: `siesta2wtb-hsx.py` { #sec-siesta-hsx }

`python siesta2wtb-hsx.py RUN.HSX` reads the HSX file itself (numpy; scipy for `--rmatrix`/`--formfactor`) and writes `siesta-<TYPE>.dat` (or `.bin`) and `basis_set-<TYPE>`, and with `--rmatrix`/`--formfactor` the position matrix and form factors: the same as `siesta2wtb.py`, for SIESTA 4 and 5 and all spin types (non-collinear and spin–orbit runs as type SOC). The basis functions come from the `<label>.ion.xml` files SIESTA writes next to the run (`--ion-dir` for another folder), built as sisl builds them: the radial table holds $R(r)/r^l$; a cubic spline of $R(r)$, zero beyond the cutoff of the file, times SIESTA’s real harmonics. The integrals use the code of `siesta2wtb.py` (bipolar quadrature for $\mathbf r$, grid for the form factors).

The HSX file holds everything the model needs in SIESTA 5 (HSX versions 1 and 2: cell, Fermi level, positions, species, orbitals $(n,l,\zeta)$, supercell index of every column, $H$ and $S$); SIESTA 4 (version 0) writes $H$, $S$ and the vectors $x_{ij}$ between the orbitals in single precision, without the cell, the positions and $E_F$, which come from the `.XV` and the first line of the `.EIG` file of the run (or `--efermi`); the lattice vector of each element is then $\mathbf R=x_{ij}-(\boldsymbol\tau_j-\boldsymbol\tau_i)$. The conventions are those sisl applies: $H$ in Ry; the stored matrix transposed in the orbitals; the non-collinear $H_{12}$ conjugated (SIESTA stores $D_2-iD_3$); spin–orbit $H_{11}=D_0+iD_4$, $H_{22}=D_1+iD_5$, $H_{12}=D_2+iD_3$, $H_{21}=D_6+iD_7$; $E_F$ subtracted from the spin-diagonal blocks; $m=-l..l$ for each $(n,l,\zeta)$.

**Fixed total spin** (`Spin.Fix`/`FixSpin`): SIESTA has one Fermi level per spin. In SIESTA 5 the down block of the HSX file differs from the down bands of SIESTA’s `.bands` by $E_F^\uparrow-E_F^\downarrow$ (a constant; the zero is $E_F^\uparrow$, the one of the file); SIESTA 4 writes $E_F=0$ in the `.EIG`, so the model keeps absolute energies unless `--efermi` is given. `siesta2wtb.py` gives the same matrices.

**Validation.** MoS$_2$ (DZP, PBE) with SIESTA 5.4.2 (HSX version 2) and 4.1.5 (version 0), NP, SP (fixed spin), non-collinear and SOC: $H(\mathbf R)$, $S(\mathbf R)$ and `basis_set` equal to those of `siesta2wtb.py` (sisl) within $10^{-11}$ eV ($3\times10^{-6}$ eV for the single-precision SIESTA 4 file); bands equal to SIESTA’s `calc.bands` within $5\times10^{-5}$ eV (SIESTA 5) and $10^{-4}$ eV (SIESTA 4) along $\Gamma$–M–K–$\Gamma$; position matrix and form factors equal to those of `siesta2wtb.py` within $2\times10^{-10}$ Å and $7\times10^{-9}$ (SIESTA 5; SIESTA 4: $5\times10^{-6}$ Å, from the positions of the `.XV`), overlap of the quadrature against SIESTA’s $S$ $3\times10^{-5}$, $F(\mathbf R;0)$ against $S$ $3.5\times10^{-5}$ (grid 0.15 Å).

### Options of `siesta2wtb-hsx.py`

--8<-- "siesta2wtb-hsx.md"

## HONPAS: `honpas2wtb-hsx.py` { #sec-honpas }

`python honpas2wtb-hsx.py RUN.HSX` is `siesta2wtb-hsx.py` for HONPAS (built on SIESTA 4.1: HSX version 0, cell and positions from the `.XV`, Fermi level from the `.EIG`). $H(\mathbf R)$, $S(\mathbf R)$ and `basis_set` are the same; what differs is the basis of `--rmatrix` and `--formfactor`. With `HFX.UseFittedNAOs` (hybrid functionals) HONPAS replaces the numerical orbitals by Gaussian fits, $\phi(\mathbf r)=N\,r^l\sum_i c_i e^{-\alpha_i r^2}\,Y_{lm}$, and $H$ and $S$ refer to them: the converter reads the $(\alpha_i,c_i)$ from the `nao2gto_fit.yml` the run writes (`--fit`; default: that file next to the HSX), not from `*.ion.xml` files. A run without fitted orbitals is a job for `siesta2wtb-hsx.py`.

```bash
python3 honpas2wtb-hsx.py RUN.HSX -o wtb --rmatrix --formfactor --mesh 45 45 1
```

**Check.** The printed `max |S(quadrature) - S(SIESTA)|` should be about $10^{-4}$. On a SiC bilayer (HSE06, DZP, 52 orbitals) it is $1.2\times10^{-4}$ with the fitted orbitals and $0.1$ with the numerical ones; $F(\mathbf R;0)$ against $S$: $1.2\times10^{-4}$.

### Options of `honpas2wtb-hsx.py`

--8<-- "honpas2wtb-hsx.md"
