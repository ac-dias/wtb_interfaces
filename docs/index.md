# WanTiBEXOS Interfaces

<div class="wtb-hero" markdown>
![WanTiBEXOS Interfaces](logo_grafeno.png)
</div>

**Interfaces from electronic-structure codes to WanTiBEXOS tight-binding models.**
FHI-aims · CRYSTAL · DFTB+ · SIESTA · OpenMX · ABACUS · CP2K · Gaussian · PySCF · GPAW · Turbomole · YAeHMOP ·
Quantum ESPRESSO + PAOFLOW · Wannier90 · phonopy

[Get started](installation.md){ .md-button .md-button--primary }
[The interfaces](interfaces/index.md){ .md-button }
[PDF manual](manual/wtb_interfaces_manual.pdf){ .md-button }
[Source on GitHub](https://github.com/ac-dias/wtb_interfaces){ .md-button }

## Introduction

**WanTiBEXOS** computes band structures, optical properties and excitons (Bethe–Salpeter equation, BSE) from a tight-binding model: the Hamiltonian matrix elements $H_{ij}(\mathbf{R})=\langle i,\mathbf 0|\hat H|j,\mathbf{R}\rangle$ between the basis functions $i$ of the home cell and $j$ of the cell at the lattice vector $\mathbf{R}$ and, when the basis is not orthogonal, the overlap $S_{ij}(\mathbf{R})=\langle i,\mathbf 0|j,\mathbf{R}\rangle$.

**WanTiBEXOS Interfaces** (`wtb_interfaces`) is the set of converters that write those models from the output of 15 electronic-structure codes (and of phonopy). Each converter is a single Python script in `source/`, runnable on its own, and writes

-   the tight-binding model ($H(\mathbf{R})$ and $S(\mathbf{R})$, or $H(\mathbf{R})$ of an orthogonal basis),

-   the basis file `basis_set-<TYPE>` (species, position, $l$, $m$, spin and name of every function),

-   where the code allows it, the **position matrix** $\langle i,\mathbf 0|\mathbf{r}|j,\mathbf{R}\rangle$ and the **form factors** $\langle i,\mathbf 0|e^{i\mathbf{Q}\cdot\mathbf{r}}|j,\mathbf{R}\rangle$ used by the BSE,

and, for three codes that compute spin–orbit coupling (SOC) but do not export it, adds the SOC term itself.

This site (also available as a [PDF manual](manual/wtb_interfaces_manual.pdf)) describes every interface and its peculiarities (Sec. [The interfaces](interfaces/index.md#sec-interfaces)), every command-line option, how the SOC term is built when the tool computes it (Sec. [Spin–orbit coupling computed by the tools](soc.md#sec-soc)), how the position matrix and the form factors are obtained (Secs. [The position matrix](rmatrix.md#sec-rmatrix) and [The form factors](formfactors.md#sec-ff)), how to run the recipes (Sec. [Recipes](recipes.md#sec-recipes)) and, last, the output files, which are the same for all interfaces (Sec. [Output files](outputs.md#sec-outputs)).

### Summary of the interfaces


<table>
<thead>
<tr>
<th style="text-align: left;">script</th>
<th style="text-align: left;">code</th>
<th style="text-align: center;">model</th>
<th style="text-align: center;">NP</th>
<th style="text-align: center;">SP</th>
<th style="text-align: center;">SOC</th>
<th style="text-align: center;"><span class="arithmatex">\(\mathbf{r}\)</span> matrix</th>
<th style="text-align: center;">form factors</th>
<th style="text-align: center;">route to <span class="arithmatex">\(H(\mathbf{R})\)</span></th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: left;"><code>aims2wtb.py</code></td>
<td style="text-align: left;">FHI-aims</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓<span class="arithmatex">\(^a\)</span></td>
<td style="text-align: center;">✓<span class="arithmatex">\(^a\)</span></td>
<td style="text-align: center;">✓<span class="arithmatex">\(^a\)</span></td>
<td style="text-align: center;"><span class="arithmatex">\(H(\mathbf{k})\)</span> FT / real space<span class="arithmatex">\(^a\)</span></td>
</tr>
<tr>
<td style="text-align: left;"><code>crystal2wtb.py</code></td>
<td style="text-align: left;">CRYSTAL</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓<span class="arithmatex">\(^b\)</span></td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>dftb2wtb.py</code></td>
<td style="text-align: left;">DFTB+</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓<span class="arithmatex">\(^c\)</span></td>
<td style="text-align: center;">✓<span class="arithmatex">\(^d\)</span></td>
<td style="text-align: center;">✓<span class="arithmatex">\(^d\)</span></td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>siesta2wtb.py</code></td>
<td style="text-align: left;">SIESTA (sisl)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>siesta2wtb-hsx.py</code></td>
<td style="text-align: left;">SIESTA 4, 5 (HSX, no sisl)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>honpas2wtb-hsx.py</code></td>
<td style="text-align: left;">HONPAS (HSX, fitted Gaussians)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>openmx2wtb.py</code></td>
<td style="text-align: left;">OpenMX</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>abacus2wtb.py</code></td>
<td style="text-align: left;">ABACUS (LCAO)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>cp2k2wtb.py</code></td>
<td style="text-align: left;">CP2K</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">—</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>gaussian2wtb.py</code></td>
<td style="text-align: left;">Gaussian 16 (PBC)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">—</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>pyscf2wtb.py</code></td>
<td style="text-align: left;">PySCF (pbc)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;"><span class="arithmatex">\(H(\mathbf{k})\)</span> FT</td>
</tr>
<tr>
<td style="text-align: left;"><code>gpaw2wtb.py</code></td>
<td style="text-align: left;">GPAW (LCAO)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓<span class="arithmatex">\(^e\)</span></td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;"><span class="arithmatex">\(H(\mathbf{k})\)</span> FT</td>
</tr>
<tr>
<td style="text-align: left;"><code>turbomole2wtb.py</code></td>
<td style="text-align: left;">Turbomole (riper)</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">orbitals <span class="arithmatex">\(\to H(\mathbf{k})\)</span> FT</td>
</tr>
<tr>
<td style="text-align: left;"><code>yaehmop2wtb.py</code></td>
<td style="text-align: left;">YAeHMOP</td>
<td style="text-align: center;">S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;"><span class="arithmatex">\(H(\mathbf{k})\)</span> FT</td>
</tr>
<tr>
<td style="text-align: left;"><code>paoflow2wtb.py</code></td>
<td style="text-align: left;">QE + PAOFLOW</td>
<td style="text-align: center;">W, S</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">—</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">centres</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;"><span class="arithmatex">\(H(\mathbf{k})\)</span> FT</td>
</tr>
<tr>
<td style="text-align: left;"><code>wannier2wtb.py</code></td>
<td style="text-align: left;">Wannier90</td>
<td style="text-align: center;">W</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">Wannier90’s</td>
<td style="text-align: center;">✓</td>
<td style="text-align: center;">real space</td>
</tr>
<tr>
<td style="text-align: left;"><code>phonopy2wtb.py</code></td>
<td style="text-align: left;">phonopy</td>
<td style="text-align: center;">W</td>
<td colspan="3" style="text-align: center;">phonons (<span class="arithmatex">\(\omega^2\)</span>)</td>
<td style="text-align: center;">—</td>
<td style="text-align: center;">—</td>
<td style="text-align: center;">real space</td>
</tr>
</tbody>
</table>


$^a$ with the FHI-aims patch of this repository (`patches/fhi-aims`), route `--realspace`. $^b$ post-SCF SOC of the effective core potentials, `crystal2wtb-soc.py`. $^c$ on-site SOC of DFTB+, rebuilt from the `SpinOrbit` block. $^d$ needs the basis functions of the Slater–Koster set (`--wfc`); approximate position matrix without them. $^e$ SOC of the PAW spheres on the LCAO basis (`--soc`). `lowdin2wtb.py` ([Löwdin orthogonalization](interfaces/lowdin.md)) turns any model S, with its position matrix and form factors, into a model W.

Model S: non-orthogonal basis ($H$ and $S$, WanTiBEXOS `DFT= S`); W: orthogonal basis (`DFT= W`).
