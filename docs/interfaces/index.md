# The interfaces { #sec-interfaces }

Each page says what the code must write, what the interface reads and does, the peculiarities of the code, the validation, and lists every option (generated from the `argparse` parser of the script, so the same text as `--help`; defaults in brackets).

| code | script | page |
|---|---|---|
| FHI-aims | `aims2wtb.py` | [FHI-aims](aims.md) |
| CRYSTAL | `crystal2wtb.py`, `crystal2wtb-soc.py` | [CRYSTAL](crystal.md) |
| DFTB+ | `dftb2wtb.py` | [DFTB+](dftb.md) |
| SIESTA | `siesta2wtb.py`, `siesta2wtb-hsx.py` | [SIESTA](siesta.md) |
| HONPAS | `honpas2wtb-hsx.py` | [SIESTA](siesta.md#sec-honpas) |
| OpenMX | `openmx2wtb.py` | [OpenMX](openmx.md) |
| ABACUS (LCAO) | `abacus2wtb.py` | [ABACUS](abacus.md) |
| CP2K | `cp2k2wtb.py` | [CP2K](cp2k.md) |
| Gaussian 16 (PBC) | `gaussian2wtb.py` | [Gaussian 16](gaussian.md) |
| PySCF (pbc) | `pyscf2wtb.py` | [PySCF](pyscf.md) |
| GPAW (LCAO) | `gpaw2wtb.py` | [GPAW](gpaw.md) |
| Turbomole (riper) | `turbomole2wtb.py` | [Turbomole](turbomole.md) |
| YAeHMOP | `yaehmop2wtb.py` | [YAeHMOP](yaehmop.md) |
| Quantum ESPRESSO + PAOFLOW | `paoflow2wtb.py` | [QE + PAOFLOW](paoflow.md) |
| Wannier90 | `wannier2wtb.py` | [Wannier90](wannier.md) |
| phonopy | `phonopy2wtb.py` | [phonopy](phonopy.md) |

One more script is not tied to a code: [`lowdin2wtb.py`](lowdin.md) turns a `DFT= S` model written by any of these interfaces into an orthogonal `DFT= W` model.
