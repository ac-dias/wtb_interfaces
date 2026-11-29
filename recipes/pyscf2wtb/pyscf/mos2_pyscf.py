# MoS2 monolayer PBE + SOC with PySCF: GTH pseudopotentials with their spin-orbit part (GTH_SOC_POTENTIALS)
# and a two-component Kohn-Sham run (KGKS, with_soc = True); then pyscf2wtb.export.
#   python3 mos2_pyscf.py      (a Python with PySCF)
import sys
sys.path.insert(0, "..")                 # pyscf2wtb.py is in the recipe folder
import pyscf2wtb
from pyscf.pbc import gto, dft

cell = gto.Cell()
cell.atom = [('Mo', (0.0, 0.0, 10.0)), ('S', (1.58, 0.9122138627, 11.586)), ('S', (1.58, 0.9122138627, 8.414))]
cell.a = [[3.16, 0.0, 0.0], [-1.58, 2.736641588224, 0.0], [0.0, 0.0, 20.0]]
cell.unit = "Angstrom"
cell.basis = "gth-dzvp-molopt-sr"
cell.pseudo = "gth-pbe-soc"          # 'SOC' in the name: the GTH potentials with spin-orbit terms
cell.verbose = 4
cell.build()

kpts = cell.make_kpts([6, 6, 1])                  # full Gamma-centred mesh (no k symmetry)
mf = dft.KGKS(cell, kpts).density_fit()
mf.xc = "pbe"
mf.with_soc = True                                 # adds (i/2) sigma.W of the GTH SOC potentials to hcore
mf.chkfile = "mos2_soc.chk"
mf.kernel()

pyscf2wtb.export(mf, outdir="../out-interface", name="pyscf", rmatrix=True)
