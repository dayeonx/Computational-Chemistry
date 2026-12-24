"""
Relaxed torsion scan of DFE with B3LYP/cc-pVDZ (NWChem): fix F-C-C-F from 0 to 360° in 3° steps and relax the rest with BFGS.
Input : none (starting coordinates in the script; continues from dfe_scan/scan.traj if it exists)
Output: dfe_scan/scan.traj, dfe_scan/energies.csv (kept here as relaxed_scan_b3lyp/)
"""
import csv
from pathlib import Path

from ase import Atoms
from ase.io import read,write
from ase.calculators.nwchem import NWChem
from ase.constraints import FixInternals
from ase.optimize import BFGS
from ase.io.trajectory import Trajectory

dfe=Atoms(
    symbols='C2F2H4',
    positions=[
        [0.000,0.000,0.000],
        [1.530,0.000,0.000],
        [-0.460,1.300,0.000],
        [1.990,0.650,1.126],
        [-0.363,-0.514,0.890],
        [-0.363,-0.514,-0.890],
        [1.893,-1.028,0.000],
        [1.893,0.514,-0.890],
    ],
    pbc=False,
)

torsion=[2,0,1,3]
rotating_group=[3,6,7]


scan_dir=Path('dfe_scan')
scan_dir.mkdir(exist_ok=True)

traj_file=scan_dir/'scan.traj'
csv_file=scan_dir/'energies.csv'

frames=read(traj_file,index=':') if traj_file.exists() else []

with csv_file.open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['angle_deg','energy_eV','relative_to_gauche_kJ_mol'])

    for step, angle in enumerate(range(0,361,3)):
        if step<len(frames):
            dfe=frames[step]
        else:
            dfe.set_constraint()
            target=angle%360
            dfe.set_dihedral(*torsion,target,indices=rotating_group)
            dfe.set_constraint(
                FixInternals(dihedrals_deg=[[target,torsion]])
            )

            dfe.calc=NWChem(
                label=str(scan_dir/'dfe'),
                dft=dict(xc='b3lyp',mult=1),
                basis='cc-pVDZ',
            )

            print(f'Target angle = {angle} deg', flush=True)
            opt=BFGS(dfe,logfile='-')
            if not opt.run(fmax=0.001,steps=200):
                raise RuntimeError(f'{angle}에서 200step 내에 수렴하지 않음.')
            dfe.set_constraint()
            with Trajectory(traj_file, 'a') as traj:
                traj.write(dfe)

        energy=dfe.get_potential_energy()
        relative=(energy-(-7572.910582))*96.485
        writer.writerow([angle,f'{energy:.9f}',f'{relative:.6f}'])
        f.flush()
