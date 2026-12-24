"""
Optimize the gauche structure of DFE in vacuum with B3LYP/cc-pVDZ (NWChem) and BFGS (fmax 0.001 eV/Å).
Input : none (starting coordinates in the script)
Output: dfe_gauche_cc-pVDZ.traj, dfe_gauche_final_cc-pVDZ.traj
"""
from ase import Atoms
from ase.calculators.nwchem import NWChem
from ase.io import write
from ase.optimize import BFGS

dfe=Atoms(
    symbols="C2F2H4",
    positions=[
        [0.000, 0.000, 0.000],
        [1.530, 0.000, 0.000],
        [-0.460, 1.300, 0.000],
        [1.990, 0.650, 1.126],
        [-0.363, -0.514, 0.890],
        [-0.363, -0.514, -0.890],
        [1.893, -1.028, 0.000],
        [1.893, 0.514, -0.890],
    ],
    pbc=False,
)

dfe.calc=NWChem(
    label="dfe_gauche_cc-pVDZ",
    xc="B3LYP",
    basis="cc-pVDZ"
)

phi_initial=dfe.get_dihedral(2,0,1,3)
print(f"Initial F-C-C-F angle = {phi_initial:.2f} deg", flush=True)

opt=BFGS(dfe, trajectory="dfe_gauche_cc-pVDZ.traj", logfile="-")
converged=opt.run(fmax=0.001, steps=200)

if not converged:
    raise RuntimeError("BFGS 결과 200step 안에 수렴하지 않음.")

write("dfe_gauche_final_cc-pVDZ.traj",dfe)
phi_final=dfe.get_dihedral(2,0,1,3)
phi_final=(phi_final+180)%360-180

print(f"Final F-C-C-F angle = {phi_final:.2f} deg")
print(f"C-C bond length = {dfe.get_distance(0,1):.4f} A")
print(f"Final energy = {dfe.get_potential_energy():.6f} eV")

