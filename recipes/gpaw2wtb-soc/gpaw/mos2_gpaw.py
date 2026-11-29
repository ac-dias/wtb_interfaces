# MoS2 monolayer PBE, LCAO dzp (GPAW), saved for gpaw2wtb.py --soc (the SOC is added after the SCF).
#   gpaw-python mos2_gpaw.py
import sys
sys.path.insert(0, "..")                     # gpaw2wtb.py is in the recipe folder
from ase import Atoms
from gpaw import GPAW, FermiDirac
import gpaw2wtb

atoms = Atoms("MoS2",
              positions=[(0.0, 0.0, 10.0), (1.58, 0.9122138627, 11.586), (1.58, 0.9122138627, 8.414)],
              cell=[[3.16, 0.0, 0.0], [-1.58, 2.736641588224, 0.0], [0.0, 0.0, 20.0]], pbc=True)
atoms.calc = GPAW(mode="lcao", basis="dzp", xc="PBE",
                  kpts={"size": (9, 9, 1), "gamma": True},        # Gamma-centred mesh
                  symmetry={"point_group": False},                  # time reversal only
                  occupations=FermiDirac(0.01), nbands="nao",          # all bands: for the comparison with
                  txt="mos2_gpaw.txt")                                 # gpaw.spinorbit.soc_eigenstates
atoms.get_potential_energy()
atoms.calc.write("mos2.gpw", mode="all")

# the model with SOC: GPAW's spin-orbit term of the PAW spheres added on the LCAO basis
gpaw2wtb.export(atoms.calc, outdir="../out-interface", name="gpaw", soc=True, rmatrix=True)

# reference: GPAW's own SOC eigenvalues on the k mesh (second variation on all bands)
from gpaw.spinorbit import soc_eigenstates
import numpy as np
soc = soc_eigenstates(atoms.calc)
np.savetxt("soc_eigenvalues_mesh.dat", soc.eigenvalues(), fmt="%.8f",
           header="eV; one line per k point of calc.get_bz_k_points(), 2 x nbands spinor eigenvalues")
np.savetxt("bz_kpoints.dat", atoms.calc.get_bz_k_points(), fmt="%.10f")
