# MoS2 monolayer PBE, LCAO dzp (GPAW), saved for gpaw2wtb.py.  gpaw-python mos2_gpaw.py
from ase import Atoms
from gpaw import GPAW, FermiDirac

atoms = Atoms("MoS2",
              positions=[(0.0, 0.0, 10.0), (1.58, 0.9122138627, 11.586), (1.58, 0.9122138627, 8.414)],
              cell=[[3.16, 0.0, 0.0], [-1.58, 2.736641588224, 0.0], [0.0, 0.0, 20.0]], pbc=True)
atoms.calc = GPAW(mode="lcao", basis="dzp", xc="PBE",
                  kpts={"size": (9, 9, 1), "gamma": True},        # Gamma-centred mesh
                  symmetry={"point_group": False},                  # time reversal only
                  occupations=FermiDirac(0.01), txt="mos2_gpaw.txt")
atoms.get_potential_energy()
atoms.calc.write("mos2.gpw")
