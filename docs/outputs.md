# Output files { #sec-outputs }

All interfaces write the same kinds of files; only the prefix changes (`<name>` is the `--name` option, e.g. `openmx`, `cp2k`, `huckel`).


| file | WanTiBEXOS keyword | content |
|:---|:---|:---|
| `<name>-<TYPE>.dat`, `tb-<type>.bin` | `PARAMS_FILE` | model, `DFT= S` (text or binary) |
| `<seed>-<TYPE>.dat` | `PARAMS_FILE` | model, `DFT= W` (Wannier90, PAOFLOW) |
| `basis_set-<TYPE>` | `BASIS_SET` | the basis of the model (mandatory in every calculation) |
| `<name>-<TYPE>_r.dat` | `BSE_CENTER_FILE` | position matrix |
| `<name>-<TYPE>_ff.bin` | `BSE_FF_FILE` | form factors |
| `<name>-<TYPE>_orb.npz`, `<seed>_wf.bin` | none (`plot_exciton.py real --orbitals`) | orbitals in real space, see [below](#sec-orbitals) |


Names that differ: `fhi_tb.ham` (FHI-aims, `--wtb`), `crystal_tb.ham` (`crystal2wtb.py`, `-o`), `dftb.ham`, `dftb_r.dat`, `dftb_ff.bin` (DFTB+), `tb-<type>.*` and `system-info-<type>.txt` (SIESTA), `<seed>_r.dat`, `<seed>_ff.bin`, `<seed>-info.txt` and `tb-NP.dat` (PAOFLOW), `seedname-<TYPE>.dat` and `seedname_ff.bin` (Wannier90), `tb_phonon.dat`, `basis_phonon.dat`, `kpoints_phonon.dat`, `bands_phonopy_ref.dat` (phonopy).

## The orbitals in real space: `--orbitals` { #sec-orbitals }

To draw an exciton in real space, `utils/plot_exciton.py real` of WanTiBEXOS needs the basis functions, which the model does not contain. Every converter writes them with `--orbitals`, in the order and with the signs of its model:

```bash
python3 siesta2wtb-hsx.py RUN.HSX --orbitals                      # + siesta-NP_orb.npz
python3 plot_exciton.py real out/exciton.bin --orbitals siesta-NP_orb.npz --hole 0 0 10.6
```

`--orbitals-only` writes just this file and leaves the others as they are. The file does not depend on the k mesh of the BSE.

| interface | file | content |
|:---|:---|:---|
| SIESTA, HONPAS, OpenMX, ABACUS, FHI-aims, CP2K, CRYSTAL, Gaussian, PySCF, GPAW, Turbomole, DFTB+, YAeHMOP | `<name>-<TYPE>_orb.npz` | radial functions and $l$, $m$, spin of each orbital (about 1 MB). It needs what `--formfactor` needs (`*.ion.xml`, `--d12`, `--wfc`, ...) |
| `lowdin2wtb.py --orbitals BASIS_orb.npz` | `<prefix>-<TYPE>_orb.npz` | the same file of the original basis plus the Loewdin expansion $T(\mathbf R)$ |
| `paoflow2wtb.py` | `<seed>_wf.bin` | the orbitals on the grid of the pw.x cutoff over the supercell of the k mesh (can take GB) |
| `wannier2wtb.py --ff-save` | `<seed>_wf.bin` | the Wannier functions on the grid of the `UNK` files, spinors included |

The converters check the radial functions against their own orbitals at random points and stop above $10^{-3}$. For GPAW the functions are the smooth ones, without the PAW part inside the spheres; for Wannier90 and PAOFLOW they are the pseudo functions. Phonopy has no orbitals.

**Layout of `_orb.npz`** (`numpy.load`): `format` = 1; `lat` (3,3), rows in Å; `kind` NP, SP or SOC; for each orbital `tau` (Å), `l`, `m`, `spin` (0 up, 1 down) and `table`; the radial functions $R(r)$ of table $t$ are `r[start[t]:start[t+1]]` (Å) and `f[...]` (Å$^{-3/2}$), to be joined by a cubic spline and zero beyond the last point. The orbital is $R(r)\,Y_{lm}$ with the real harmonics of `basis_set` ($p_x\propto+x$). From `lowdin2wtb.py`, also `T_R` (cells) and `T`: $\phi'_{j\mathbf k}=\sum_i T_{ij}(\mathbf k)\,\phi_{i\mathbf k}$, $T(\mathbf k)=\sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}T(\mathbf R)$.

## The model, `DFT= S`, text layout

Nine header lines, then one line per matrix element:

```text
SOC                                   <- type: NP, SP or SOC
0.000000000000e+00                    <- scissor operator (eV)
0.000000000000e+00                    <- Fermi level (eV); 0 when the file holds H - E0 S
 3.16  0.00  0.00                     <- lattice vector a1 (Angstrom)
-1.58  2.73  0.00                     <- a2
 0.00  0.00 23.17                     <- a3
110                                   <- number of basis functions N (2n for SP and SOC)
97                                    <- number of lattice vectors
#rcell x   rcell y   rcell z   i   j   ReH   ImH   S
x y z   i   j   Re H_ij(R)   Im H_ij(R)   S_ij(R)
...
```

$(x,y,z)$ is the Cartesian translation of the cell $\mathbf{R}$ in Å, $i$ the row and $j$ the column (1-based). For each $\mathbf{R}$ the $N^2$ elements are listed with $i$ running fastest. For SP the off-diagonal spin blocks are zero; for SOC the overlap of the spin-flip blocks is zero.

## The model, `DFT= S`, binary layout `WTBTB001`

Written by `siesta2wtb.py` (default) and by every other `DFT= S` interface with `--format binary` (the name of the text file with `.bin`; their default is text), and read with `PARAMS_FORMAT= "binary"` (WanTiBEXOS, branch `mpi-dev`; without `PARAMS_FORMAT` it detects the layout); `source/wtb_tbfile.py` converts between the layouts (`info`, `convert`). `DFT= W` has no binary layout. The same numbers in single precision, only the non-zero elements (20 bytes each instead of $\sim130$ of text, and no parsing). Little endian, Fortran stream access:


<table>
<thead>
<tr>
<th style="text-align: right;">offset</th>
<th style="text-align: left;">type</th>
<th style="text-align: left;">content</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: right;">0</td>
<td style="text-align: left;">char(8)</td>
<td style="text-align: left;"><code>'WTBTB001'</code></td>
</tr>
<tr>
<td style="text-align: right;">8</td>
<td style="text-align: left;">int32</td>
<td style="text-align: left;">version (1)</td>
</tr>
<tr>
<td style="text-align: right;">12</td>
<td style="text-align: left;">int32</td>
<td style="text-align: left;"><span class="arithmatex">\(N\)</span>, number of basis functions</td>
</tr>
<tr>
<td style="text-align: right;">16</td>
<td style="text-align: left;">int32</td>
<td style="text-align: left;">number of lattice vectors <span class="arithmatex">\(n_\mathrm{vec}\)</span></td>
</tr>
<tr>
<td style="text-align: right;">20</td>
<td style="text-align: left;">float32</td>
<td style="text-align: left;">scissor (eV)</td>
</tr>
<tr>
<td style="text-align: right;">24</td>
<td style="text-align: left;">float32</td>
<td style="text-align: left;">Fermi level (eV)</td>
</tr>
<tr>
<td style="text-align: right;">28</td>
<td style="text-align: left;">char(4)</td>
<td style="text-align: left;">type <code>NP</code>, <code>SP</code>, <code>SOC</code> (blank padded)</td>
</tr>
<tr>
<td style="text-align: right;">32</td>
<td style="text-align: left;">float32(3,3)</td>
<td style="text-align: left;">lattice vectors (Å)</td>
</tr>
<tr>
<td style="text-align: right;">68</td>
<td style="text-align: left;">float32(<span class="arithmatex">\(n_\mathrm{vec}\)</span>,3)</td>
<td style="text-align: left;">Cartesian translation of each cell: all <span class="arithmatex">\(x\)</span>, all <span class="arithmatex">\(y\)</span>, all <span class="arithmatex">\(z\)</span></td>
</tr>
<tr>
<td colspan="3" style="text-align: left;">then, for each lattice vector:</td>
</tr>
<tr>
<td style="text-align: right;"></td>
<td style="text-align: left;">int64</td>
<td style="text-align: left;"><span class="arithmatex">\(n_{nz}\)</span>, stored elements of this cell</td>
</tr>
<tr>
<td style="text-align: right;"></td>
<td style="text-align: left;">int32(<span class="arithmatex">\(n_{nz}\)</span>)</td>
<td style="text-align: left;">row index <span class="arithmatex">\(i\)</span> (1-based)</td>
</tr>
<tr>
<td style="text-align: right;"></td>
<td style="text-align: left;">int32(<span class="arithmatex">\(n_{nz}\)</span>)</td>
<td style="text-align: left;">column index <span class="arithmatex">\(j\)</span></td>
</tr>
<tr>
<td style="text-align: right;"></td>
<td style="text-align: left;">float32(<span class="arithmatex">\(n_{nz}\)</span>) <span class="arithmatex">\(\times3\)</span></td>
<td style="text-align: left;">Re <span class="arithmatex">\(H\)</span> (eV), Im <span class="arithmatex">\(H\)</span> (eV), <span class="arithmatex">\(S\)</span></td>
</tr>
</tbody>
</table>


`source/wtb_tbfile.py` inspects and converts between the two layouts:

```bash
python3 source/wtb_tbfile.py info    tb-soc.bin
python3 source/wtb_tbfile.py convert tb-soc.dat tb-soc.bin   # direction from the input layout
```

## The model, `DFT= W`

Orthogonal basis (Wannier90, PAOFLOW, phonopy): a WanTiBEXOS header followed by Wannier90’s `seedname_hr.dat` as it is:

```text
SOC                 <- type (NP, SP or SOC)
0.000000            <- scissor (eV)
-1.200000           <- Fermi level (eV)
a1                  <- three lattice vectors (Angstrom)
a2
a3
<seedname_hr.dat>:  comment line, num_wann, nrpts, the degeneracies of the R vectors
                    (15 per line), then  R1 R2 R3  m  n  Re H_mn(R)  Im H_mn(R)
```

For a spin-polarized Wannier90 model (type `SP`) the header is followed by the complete `hr.dat` of the spin-up run and then the complete `hr.dat` of the spin-down run. Here $\mathbf{R}$ is in integer units of the lattice vectors and the degeneracy weights enter the Fourier sum. phonopy writes $D(\mathbf{R})$ in this layout with Fermi level and scissor 0 and `ffactor` 1.

## The basis file `basis_set-<TYPE>`

One line per basis function, in the order of the matrices:

```text
#bindex aspecie ax ay az l m spin orbital
1   Mo   0.00000000   1.82442018   11.58500000   0   0   1   s
2   Mo   0.00000000   1.82442018   11.58500000   1  -1   1   py
...
56  Mo   0.00000000   1.82442018   11.58500000   0   0  -1   s
```

index, species, position (Å), $l$, $m$ (Sec. [Real spherical harmonics and orbital names](conventions.md#sec-lm)), spin ($1$ up, $-1$ down; for NP all 0) and orbital name. WanTiBEXOS reads it with `BASIS_SET=`, which is mandatory in every calculation, and checks the number of functions and the spin column against the model. For SOC the spin-up block comes first, then the spin-down block (Wannier90: alternating). phonopy writes instead `basis_phonon.dat`: species, mass (amu), position and Cartesian component x/y/z of the displacement.

## The position matrix `*_r.dat` { #sec-out-r }

The layout of Wannier90’s `seedname_r.dat`:

```text
openmx2wtb.py: <m,0|r|n,R> (Angstrom) of the OpenMX basis of mos2_soc.scfout
110                 <- number of basis functions
97                  <- number of lattice vectors
R1 R2 R3   m   n   Re X   Im X   Re Y   Im Y   Re Z   Im Z
...
```

with integer $\mathbf{R}$, $m$ (the home-cell function) running fastest, values in Å in the absolute frame of `basis_set-*`; the matrix is spin diagonal (zero spin-flip elements are written).

## The form factors `*_ff.bin`

Little endian, Fortran stream access:


| type | content |
|:---|:---|
| char(8) | `'WTBFF001'` |
| int32 | `norb`, `nR`, `nQ`, `ndir`, `nexc`, `mesh(3)` |
| real(8) | `ecut` (eV) |
| real(8)(3,3) | lattice, `lat(:,i)` $=\mathbf a_i$ (Å) |
| real(8)(3,norb) | orbital centres (Å) |
| int32(3,nR) | lattice vectors $\mathbf{R}$ in units of $\mathbf a_i$ |
| real(8)(3,nQ) | $\mathbf{Q}$ in units of $\mathbf b_i$: the `ndir` direct ones, then the `nexc` exchange ones |
| complex(4)(norb,norb,nR,nQ) | $F(m,n,i_R,i_Q)=\langle m,\mathbf 0|e^{i\mathbf{Q}\cdot\mathbf{r}}|n,\mathbf{R}\rangle$ |


For SP and SOC models `norb` is the full $2n$: the operator is spin diagonal, so the same $F$ is written in both spin blocks and the spin-flip blocks are zero.

## Auxiliary files

-   `k-points_for_FHI.dat` (`aims2wtb.py --kpoints`): `Mesh_k` and the `output band` lines to paste into `control.in`.

-   `system-info-<type>.txt` (SIESTA), `<seed>-info.txt` (PAOFLOW): what was read, projectability and checks.

-   `kpoints_phonon.dat`, `bands_phonopy_ref.dat` (phonopy `--band`): a WanTiBEXOS k path and phonopy’s reference $\omega^2$ on it.
